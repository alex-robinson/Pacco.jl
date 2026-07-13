# =============================
#     Program: misc.jl
#     Aim: multiple functions for different tasks 
#     Author: Sergio Pérez-Montero, 2022.11.25
# =============================

"""
    write_run_info(outpath, expname, params)
writes the running information in `run-info.txt`
"""
function write_run_info(outpath::String, expname::String, params)
    isfile(outpath * "/params.jl") && rm(outpath * "/params.jl")
    f = open(outpath * "/params.jl", "w")
    write(f, "Base.@kwdef mutable struct Params{T<:AbstractFloat}\n")

    nms = fieldnames(typeof(params))
    for i in eachindex(nms)
        valuei = getfield(params, nms[i])

        if typeof(valuei) == String
            write(f, "  $(nms[i])::String = \"$(valuei)\" \n")
        elseif typeof(valuei) == Bool
            write(f, "  $(nms[i])::Bool = $(valuei)\n")
        else
            write(f, "  $(nms[i])::T = $(valuei)\n")
        end
    end
    write(f, "end \n")
    close(f)
end

"""
    get_index_from_time(time, times2find; tol)
finds the index required in time series

## Attributes
* time        --> time vector
* times2find  --> times to find in time vector (ONLY two elements)
"""
function get_index_from_time(time::Vector, times2find::Vector; tol = 1e-5)
    idx1, idx2 = 1, 2

    for i in eachindex(time)
        error = abs.(time[i] .- times2find) ./ abs.(times2find .+ tol)  # to avoid 1/0

        if error[1] < tol
            idx1 = i
        end
        if error[2] < tol
            idx2 = i
        end
    end
    return (idx1, idx2)
end

"""
    get_runs(experiment)
gets the experiment or experiments given a string or a vector of strings
"""
function get_runs(experiment)
    if typeof(experiment) == String
        if split(experiment, "/")[1] == "output"
            out_path = pwd() * "/" * experiment * "/"
            new_experiment = join(split(experiment, "/")[2:end], "/")
        else
            out_path = pwd() * "/output/" * experiment * "/"
            new_experiment = experiment
        end

        if isfile(out_path * "/pacco.nc")   # one run
            labels = [new_experiment]
            desired_runs = out_path .* ["/pacco.nc"]
        else    # ensemble of runs
            elements = readdir(out_path .* "/runs/")
            desired_runs = out_path .* "/runs/" .* elements .* "/pacco.nc"
            labels = [split.(desired_runs[i], "/")[end-1] for i in eachindex(desired_runs)]
        end
    elseif typeof(experiment) == Vector{String}
        out_path = pwd() .* "/output/" .* experiment .* "/"
        labels = experiment
        desired_runs = out_path .* "/pacco.nc"
        new_experiment = experiment
    end
    return desired_runs, labels, new_experiment
end

@doc """
    unpack_lhs:
        takes a matrix row and generate a dictionary with keys(d)=orig_keys and typeof(d[key]) = types
"""
function unpack_lhs(m, row, types, orig_keys)
    mpos = m[row, :]
    d = []
    for j in eachindex(mpos)
        push!(d, types[j](mpos[j]))
    end
    d = Dict(orig_keys .=> d)
    return d
end

@doc """
    gen_lhs:
        Generate a Latin Hypercube Sampling for PACCO ensembles using LatinHypercubeSampling.jl
        par2per     --> Dictionary with parameters to permute, key => (min, max)
        nsim        --> number of simulations (number of sample points)
        ngns        --> number of generations
        pars_type   --> mode of operation: 1 = all continuous, 2 = mix, 3 = read pars_type_list
        pars_type_list --> List of parameters type: Continuous() or Categorical(ncatvals, catWeight)

        Based on example from:
            https://mrurq.github.io/LatinHypercubeSampling.jl/stable/man/lhcoptim/
"""
function gen_lhs(par2per::Dict, nsim::Int; ngens=5, pars_type=1, pars_type_list=[], ncatvals=2, catWeigth=0.0025)
    # Generate a vector with [min, max] values
    minmax = [par2per[i] for i in keys(par2per)]

    # Get types of parameters
    types = [typeof.(par2per[key][1]) for (key, value) in par2per]

    if pars_type == 1  # assume all parameters are Continuous()        
        # Plan the LHS
        nds = length(par2per)
        plan, _ = LHCoptim(nsim, nds, ngens)
        types = [Float64 for (key, value) in par2per]
    else    # assume continuous and boolean categorical parameters
        if pars_type == 2
            dims::Vector{LHCDimension} = []
            for (ky, vl) in par2per
                if (vl[1] in [true, false]) && (vl[2] in [true, false])
                    ncatvals = 2
                    push!(dims, Categorical(ncatvals, catWeigth))
                else
                    push!(dims, Continuous())
                end
            end 
        else
            dims = pars_type_list
        end
        # Plan the LHS
        nds = length(par2per)
        initialSample = randomLHC(nsim, dims)
        plan = LHCoptim!(initialSample, ngens; dims=dims)[1]     
    end

    # Scale plan
    scaled_plan = scaleLHC(plan, minmax)
    scaled_plan_dict = [unpack_lhs(scaled_plan, i, types, keys(par2per)) for i in 1:size(scaled_plan)[1]]
    
    return scaled_plan, scaled_plan_dict
end

@doc """
    calc_comb
        takes a list of vectors and returns the number of possible combinations
"""
function calc_comb(d::Vector)
    # returns number of combinations between elements of d
    n = 1
    for i in 1:length(d)
        n = n * length(d[i])
    end
    return n
end

@doc """
    calc_permutations  
        Takes a dictionary of variables => [list of values] and
        returns a list of dictionaries with all the possible permutations
"""
function calc_permutations(d::Dict)
    # calculate lengths
    lengths, d_keys, d_values = [], collect(keys(d)), collect(values(d))
    for (key, value) in d
        push!(lengths, length(value))
    end
    maxlen, minlen, nvars = maximum(lengths), minimum(lengths), length(d)

    # generate a list with the permutations
    ncomb = calc_comb(d_values)
    list_of_perm = Array{Any}(undef, (ncomb, nvars)) # ncomb, nvariables
    for i in 1:length(d_values)
        ncombi = calc_comb(d_values[i:end])
        list_of_perm[:, i] = repeat(d_values[i], inner=Int(ncombi / length(d_values[i])), outer=Int(ncomb / ncombi))
    end
    list_of_perm = [list_of_perm[i, :] for i in 1:size(list_of_perm)[1]] # transform to list of lists

    # create the list of dictionaries
    perm = []
    for i in 1:ncomb
        push!(perm, Dict(d_keys .=> list_of_perm[i]))
    end
    return perm
end