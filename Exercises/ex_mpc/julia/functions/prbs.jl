# ---------------------------------------------------------------------
# Pseudo-Random Binary Sequence
# ---------------------------------------------------------------------
#
# Julia counterpart of r/functions/prbs.R.  Used in Question 8 to generate a
# price signal that jumps between two levels at pseudo-random times.

"""
    prbs(n; init_register = 666, λ = 1)

Generate a pseudo-random binary sequence of 0s and 1s using a shift register
with feedback (the taps follow Godfrey, 1980).

  `n`              length of the shift register, between 2 and 11.  The
                   sequence repeats itself after `2^n - 1` values, so the
                   result has length `(2^n - 1) * λ`.
  `init_register`  initial content of the register.  Any positive integer
                   works; it only decides where in the cycle we start.
  `λ`              how many samples each value is held for, i.e. the shortest
                   period in which the signal can change.
"""
function prbs(n::Integer; init_register::Integer = 666, λ::Integer = 1)
    2 <= n <= 11 || error("n must be between 2 and 11, got $n")

    # The register, as a vector of bits, least significant bit first.
    register = [((init_register >> (k - 1)) & 1) == 1 for k in 1:32]

    sequence_length = 2^n - 1
    x = zeros(Int, sequence_length)

    for i in 1:sequence_length
        # Feedback: which positions of the register are combined depends on n
        if n <= 4 || n == 6
            register[n+1] = xor(register[1], register[2])
        elseif n == 5 || n == 11
            register[n+1] = xor(register[1], register[3])
        elseif n == 7 || n == 10
            register[n+1] = xor(register[1], register[4])
        elseif n == 8
            register[n+1] = isodd(register[1] + register[5] + register[6] + register[7])
        elseif n == 9
            register[n+1] = xor(register[1], register[5])
        end

        # Read off the output, then shift the register one position
        x[i] = register[1] ? 1 : 0
        register[1:n] = register[2:(n+1)]
    end

    # Hold every value for λ samples
    return repeat(x, inner = λ)
end
