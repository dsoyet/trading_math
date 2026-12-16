isdefined(@__MODULE__, :study163) || include("E163.jl")
function duration168(i)
    r=path163(i)
    b=book163(r)
    bins=[Int[] for _ in 1:10]
    for j in 2:length(b.plans)
        q=b.plans[j]
        count(a->a!=1 && b.arcs[a][3]==0,q)==1 || continue
        push!(bins[medianhold163(b,j)÷128],j)
    end
    io=IOBuffer()
    each163(r,b) do kind,k,s
        kind in (:joint,:ind,:entry,:exit,:mix) || return
        for h in (1,2,4,8,10)
            best=zeros(Int,6)
            for j in bins[h]
                for l in 1:6
                    allowed163(modes163[l],4,b.tags[j]) && (best[l]=max(best[l],s[j].g))
                end
            end
            println(io,join((i,kind,k,128h,best...),","))
        end
    end
    String(take!(io))
end
function batch168()
    out=fill("",24)
    Threads.@threads for i in 1:24
        out[i]=duration168(i)
    end
    "path,kind,K,hold,A,B,C,D,E,F\n"*join(out)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E168.csv"),batch168())
end
