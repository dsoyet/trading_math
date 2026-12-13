include("tables.jl")
function main()
    rows=vcat([table("E022-$g.csv") for g=1:5]...)
    @assert length(rows)==240 && all(x->x.status=="OPTIMAL",rows)
    pairs=map(grouped(x->x.id,rows)) do (id,rs)
        a,b=rs
        @assert a.scope=="original" && b.scope=="all" && a.sha256==b.sha256
        @assert a.forced+a.avoided<=1 && b.forced+b.avoided<=1
        (;id,rho=a.rho,original=a.forced,all=b.forced,lo=a.forced+b.avoided-1,hi=1-a.avoided-b.forced)
    end
    writetable("E022-pairs.csv",pairs)
    eps=sqrt(2log(40)/120)
    println("Hoeffding paired 95% ",(mean(x.lo for x in pairs)-eps,mean(x.hi for x in pairs)+eps))
    println("max inner-outer ",maximum(x.tvMinH-x.tvMinL for x in rows)," min margin ",minimum(x.margin for x in rows))
    for (rho,rs) in grouped(x->x.rho,pairs)
        println(rho," ",(sum(x.original for x in rs),sum(x.all for x in rs),sum(x.lo for x in rs),sum(x.hi for x in rs)))
    end
end
main()
