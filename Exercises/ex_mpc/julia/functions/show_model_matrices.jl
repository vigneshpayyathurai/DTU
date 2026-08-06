# ---------------------------------------------------------------------
# Printing matrices so that they can actually be read
# ---------------------------------------------------------------------

using Printf

"""
    print_matrix(title, M; rows, cols)

Print a matrix one row per line, with row and column labels and four
significant digits.

Used for the model matrices in Question 3, and for the prediction matrices
Φx and Gu of the condensed formulation.
"""
function print_matrix(title, M; rows, cols)
    label_width = maximum(length, rows)

    println(title)
    println(" "^(label_width + 4) * join(lpad(c, 11) for c in cols))

    for i in axes(M, 1)
        cells = join(@sprintf("%11.4g", M[i, j]) for j in axes(M, 2))
        println("    " * rpad(rows[i], label_width) * cells)
    end

    println()
end


"""
    show_model_matrices()

Print the matrices of the model, so that you can have a look at them and
check that they make sense (Question 3).

Reads the matrices built by q3_model_setup.jl, so run that first.

Read the state matrices row by row: the row says which state is changing, the
column says which state (or input) drives that change.
"""
function show_model_matrices()
    states = ["Ti", "Tm"]
    inputs = ["Ta", "Φ", "Gv"]

    @printf("Sampling time Δt = %.4f hours (%d minutes)\n\n", Δt, round(Int, Δt * 60))

    println("CONTINUOUS TIME     dX = A·X dt + B·U dt + σ dw,   Y = C·X + D·U")
    println()
    print_matrix("A", A; rows = states, cols = states)
    print_matrix("B  (air heating)", B_air; rows = states, cols = inputs)
    print_matrix("B  (floor heating)", B_floor; rows = states, cols = inputs)
    print_matrix("C", C; rows = ["Y"], cols = states)
    print_matrix("D", D; rows = ["Y"], cols = inputs)

    println("DISCRETE TIME       X[k+1] = Ad·X[k] + Bd·U[k],   Y[k] = Cd·X[k] + Dd·U[k]")
    println()
    print_matrix("Ad", Ad; rows = states, cols = states)
    print_matrix("Bd (air heating)", Bd_air; rows = states, cols = inputs)
    print_matrix("Bd (floor heating)", Bd_floor; rows = states, cols = inputs)
    print_matrix("Cd", Cd; rows = ["Y"], cols = states)
    print_matrix("Dd", Dd; rows = ["Y"], cols = inputs)

    println("SYSTEM NOISE")
    @printf("    σi = %.4g   (indoor air)\n", σi)
    @printf("    σm = %.4g   (thermal mass)\n", σm)
    println()

    return nothing
end
