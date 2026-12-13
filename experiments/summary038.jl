include("tables.jl")
function main38()
    paired=table("E035-paired.csv")
    base=Dict((a.id,a.variant)=>a.lo for f in ("E012.csv","E012-retry.csv") for a in table(f) if a.status=="OPTIMAL")
    rows=[a for g=1:3 for d in ("D1","D2") for a in table("E038-$g-$d.csv")]
    @assert length(rows)==48
    r38=NamedTuple[]
    for a in rows
        b=only(filter(b->b.d==a.profile && b.id==a.id && b.bound==a.B,paired))
        v=base[a.id,a.profile]
        @assert (b.hits==0)==Bool(a.active)
        @assert a.hi<=b.yes*v+1e-6 && a.status=="OPTIMAL" && a.gap<1e-6
        act=Bool(a.active) ? a.lo/v : b.yes
        quiet=Bool(a.active) ? b.yes : a.lo/v
        push!(r38,(;b.id,b.d,b.perUnit,v,act,quiet,breach=b.no))
    end
    writetable("E038-partition.csv",r38)
    for (k,g) in grouped(a->(a.d,a.perUnit),r38)
        println((k,mean(1-a.act for a in g),mean(1-a.quiet for a in g)))
        for u in (1.,.99,.95,.9)
            println((u,[count(a->getproperty(a,m)>=u-1e-6,g) for m in (:act,:quiet,:breach)],
              count(a->max(a.quiet,a.breach)<u-1e-6,g)))
        end
    end
end
main38()
