include("tables.jl")
function main41()
    rows=[r for g=1:3 for r in table("E041-$g.csv")]
    @assert length(rows)==108
    out=NamedTuple[]
    for ((id,L),g) in grouped(a->(a.id,a.initial),rows)
        @assert all(a->a.status=="OPTIMAL" && a.gap<1e-6 && a.violation<1e-6,g)
        at(s)=only(filter(a->a.policy==s,g))
        v=at("base")
        u=at("short")
        w=at("long")
        @assert abs(max(u.lo,w.lo)-v.lo)<1e-6
        push!(out,(;id,L,V=v.lo,holding=v.holding,longest=v.longest,maxLev=v.maxLev,
            costShort=1-u.lo/v.lo,costLong=1-w.lo/v.lo))
    end
    writetable("E041-contrast.csv",out)
    for (L,g) in grouped(a->a.L,out)
        println((L,mean(a.V for a in g),mean(a.holding for a in g),mean(a.longest for a in g),mean(a.maxLev for a in g),
              mean(a.costShort for a in g),count(a->a.costShort>.0100001,g),count(a->a.costLong>.0100001,g)))
    end
    for (id,g) in grouped(a->a.id,out)
        @assert issorted([a.V for a in g];rev=true)
        println((id,[round(a.costShort;digits=4) for a in g]))
    end
end
main41()
