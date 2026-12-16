include("E158.jl")
function thresholds158(r)
    plans=[profile(q,r,0,1) for q in Iterators.product(ntuple(_->-2:2,5)...)]
    U=maximum(p.g for p in plans)
    map(cuts158) do t
        good=filter(p->100*p.g>=t*U,plans)
        a=minimum(p.a for p in good)
        b=minimum(p.b for p in good) # b is five times new-peak pressure
        floorP=minimum(max(32+p.a,p.b) for p in good)
        (;U,t,xP=max(0,b-5),xB=max(0,a-1),floorP,floorB=4+a)
    end
end
function output159()
    io=IOBuffer()
    println(io,"id,U,percent,xP,xB,requiredP,requiredB")
    for (i,r) in enumerate(artificial()),row in thresholds158(r)
        println(io,join((i,values(row)...),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E159.csv"),output159())
end
