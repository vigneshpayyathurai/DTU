# ---------------------------------------------------------------------
# Printing an optimisation problem without the digit noise
# ---------------------------------------------------------------------
#
# JuMP's `print(model)` writes every coefficient with full precision:
#
#   comfort_lower[1] : 0.1332339553627366 Φ[1] + slack[1] ≥ -0.4299429921333662
#
# which makes even a four step problem hard to read.  `print_model` prints
# the same thing with the numbers rounded:
#
#   comfort_lower[1] : 0.1332 Φ[1] + slack[1] ≥ -0.4299
# ---------------------------------------------------------------------

using JuMP

"""
    print_model(model; digits = 4)

Print a JuMP model with the coefficients rounded, so that the structure of
the linear program is readable.  Only the printout is rounded — the model
itself is untouched.
"""
function print_model(model; digits = 4)
    s = sprint(print, model)
    println(replace(s, r"-?\d+\.\d+([eE][-+]?\d+)?" =>
        t -> string(round(parse(Float64, t); digits = digits))))
end
