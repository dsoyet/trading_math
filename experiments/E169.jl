isdefined(@__MODULE__, :study163) || include("E163.jl")
# Distinguish each mode's own release target from the common A target.
function study169(i)
    r=path163(i)
    b=book163(r)
    io=IOBuffer()
    each163(r,b) do kind,k,s
        best=zeros(Int,72)
        for j in eachindex(s)
            t=b.tags[j]+1
            best[t]=max(best[t],s[j].g)
        end
        for m in modes163[1:6]
            tags=allowedtags163[findfirst(==((m,4)),configs163)]
            u=maximum(best[t] for t in tags)
            need=fill(NA163,2,3)
            for j in eachindex(s)
                p=s[j]
                100*p.g<95u && continue
                allowed163(m,4,b.tags[j]) || continue
                for (l,cut) in enumerate((100,99,95))
                    100*p.g>=cut*u || continue
                    need[1,l]=min(need[1,l],need163(p,:P))
                    need[2,l]=min(need[2,l],need163(p,:R))
                end
            end
            println(io,join((i,kind,k,m,u,need[1,:]...,need[2,:]...),","))
        end
    end
    String(take!(io))
end
function batch169()
    out=fill("",24)
    Threads.@threads for i in 1:24
        out[i]=study169(i)
    end
    "path,kind,K,mode,own,P100,P99,P95,R100,R99,R95\n"*join(out)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E169.csv"),batch169())
end
