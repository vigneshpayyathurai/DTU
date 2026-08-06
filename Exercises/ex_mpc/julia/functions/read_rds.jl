# ---------------------------------------------------------------------
# Reading a file saved by R — the counterpart of R's readRDS()
# ---------------------------------------------------------------------

using RData
using CodecZlib
using Logging

"""
    read_rds(path)

Read an `.rds` file written by R's `saveRDS`, and return its contents as a
dictionary that can be indexed by name, e.g. `L["A"]`.

R compresses these files by default, and RData.jl cannot sniff the file
format through the decompression stream, so we unpack the file ourselves
first and hand it the plain bytes.
"""
function read_rds(path::AbstractString)
    bytes = read(path)

    # gzip files start with these two magic bytes
    if length(bytes) > 2 && bytes[1] == 0x1f && bytes[2] == 0x8b
        bytes = transcode(GzipDecompressor, bytes)
    end

    plain_file = tempname() * ".rds"
    write(plain_file, bytes)

    # The saved CTSM fit contains an R S4 object that RData.jl cannot
    # translate.  We do not need it, so silence the warning about it.
    return with_logger(NullLogger()) do
        RData.load(plain_file)
    end
end
