include("tables.jl")
function main42()
    rows=[r for i=1:4 for r in table("E042-$i.csv")]
    @assert length(rows)==160
    results=NamedTuple[]
    for ((e,H),g) in grouped(r->(r.e,r.H),rows), a in (.999,.99,.95,.90)
        @assert all(r->r.status=="OPTIMAL" && abs(r.innerGap)<1e-5 && r.lo<=r.noAddUpper+1e-6,g)
        yes=count(r->r.lo>=a*r.Vhi+1e-6,g)
        no=count(r->r.noAddUpper<a*r.Vlo-1e-6,g)
        push!(results,(;e,H,a,yes,no,open=length(g)-yes-no,avgLower=mean(r.lowerCost for r in g),avgUpper=mean(r.upperCost for r in g)))
    end
    writetable("summary042.csv",results)
end
main42()
