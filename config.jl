# =============================
#   Program: config.jl
#   Aim: This script configures the dependencies for using PACCO
#   Author: Sergio Pérez Montero
#   Date: 25.10.2022
# =============================
using Pkg
Pkg.activate(".")
Pkg.instantiate()

# Check if output/ directory is present
if isdir("output") == false
    mkdir("output")
end

# Check if data/ directory is present
if isdir("data") == false
    println("`data` directory is not present")
end

display("**** PACCO ready ****")


