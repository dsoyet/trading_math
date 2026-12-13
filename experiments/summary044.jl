include("tables.jl")
function main44()
    inner=Dict((r.e,r.i,r.H)=>r for g=1:4 for r in table("E042-$g.csv"))
    alt=Dict((r.e,r.i,r.H)=>r for g=1:4 for r in table("E044-$g.csv"))
    rows=[r for g=1:4 for r in table("E043-$g.csv")]
    @assert length(rows)==length(inner)==160
    details=NamedTuple[]
    for r in rows
        @assert r.status=="OPTIMAL" && abs(r.gap)<1e-5 && r.violation<1e-7
        a=inner[r.e,r.i,r.H]
        b=alt[r.e,r.i,r.H]
        @assert b.status=="OPTIMAL" && abs(b.innerGap)<1e-5 && b.violation<1e-7
        a=b.lo>a.lo ? b : a
        @assert r.upper>=a.lo-1e-6
        push!(details,(;r.e,r.i,r.H,a.Vlo,a.Vhi,a.lo,r.upper,r.lowerCost,a.upperCost))
    end
    writetable("E044-paired.csv",details)
    results=NamedTuple[]
    for ((e,H),g) in grouped(r->(r.e,r.H),details), a in (1.,.999,.99,.95,.90)
        yes=count(r->r.lo>=a*r.Vhi+1e-6,g)
        no=count(r->r.upper<a*r.Vlo-1e-6,g)
        push!(results,(;e,H,a,yes,no,open=length(g)-yes-no,avgLower=mean(r.lowerCost for r in g),avgUpper=mean(r.upperCost for r in g)))
    end
    writetable("summary044.csv",results)
end
main44()
