include("E175.jl")
# Reset the future clock at the current observed quote without changing past marks.
function remaining177(a,b)
    base=scene174(wave174).p
    tail=scene174((0,-8,20,20,20,20),a,b).p
    Scene174(vcat(base[1:769],12 .+ tail[2:513]),0)
end
function batch177()
    io=IOBuffer()
    println(io,"K,stretch,mode,account,e,m,flat,target,q0,q2,q4,q6,q8")
    for k in 0:4,l in 0:2
        scenes=[remaining177(a,b) for a in 4-l:4+l for b in -k:k]
        for mode in (:E,:F,:U),a in accounts174[1:5]
            v=actions175(scenes,(0,2,6),findfirst(==(mode),modes174),a)
            println(io,join((64k,25l,mode,a...,128,208,v...),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E177.csv"),batch177())
end
