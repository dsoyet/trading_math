# Recreate the frozen Gaussian increments only. No solver or experiment runs.
include("../src/data.jl")
dir = joinpath(root, "datasets", "D017")
mkpath(dir)
for i in 1:16
    id = "D017-" * lpad(i, 2, '0')
    rows = readlines(joinpath(out, "phase2", "E028-$(mod1(i,4)).csv"))[2:end]
    entries = [split(row, ',') for row in rows if startswith(row, id * ",")]
    @assert length(entries) == 13
    seed, expected = only(unique([(parse(Int,r[2]), r[3]) for r in entries]))
    @assert seed == 1710000+i
    file = joinpath(dir, id * ".bin")
    if !isfile(file)
        x = randn(Xoshiro(seed), 2^22 + 60000)
        @assert bytes2hex(sha256(reinterpret(UInt8, x))) == expected
        atomic(io -> write(io,x), file)
    end
    @assert digest(file) == expected
end
println("PASS: 16 D017 Gaussian paths")
