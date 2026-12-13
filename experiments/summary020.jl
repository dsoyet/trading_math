include("tables.jl")
function main()
    rows=table("E020.csv")
    @assert length(rows)==128
    for ((sample,c),rs) in grouped(x->(x.i<=32 ? "explore" : "repeat",x.c),rows)
        feasible=filter(x->x.status=="EXACT_DP",rs)
        losses=[1-x.lo/x.base for x in feasible]
        println(sample," ",c," feasible, base W>=5, base pass, avg and median loss ",
            (length(feasible),count(x->x.winners>=5,rs),sum(x.already for x in rs),mean(losses),median(losses)))
    end
    p=vcat([table("E021-$g.csv") for g=1:5]...)
    @assert length(p)==960
    println("gap,margin,violation ",(maximum(x.gap for x in p),minimum(x.margin for x in p),maximum(x.violation for x in p)))
    stats=map(grouped(x->(x.scope,x.alpha),p)) do ((scope,alpha),rs)
        (;scope,alpha,must=sum(x.forced for x in rs),canAvoid=count(x->x.hi<=x.noRiskTV+1e-6,rs),
          minchange=mean(x.lo-x.noRiskTVupper for x in rs),medianchange=median(x.lo-x.noRiskTVupper for x in rs),
          maxgap=maximum(x.gap for x in rs))
    end
    writetable("E021-groups.csv",stats)
end
main()
