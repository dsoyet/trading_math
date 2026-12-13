include("tables.jl")
function summarize006()
    paths=vcat([table("E006-$d.csv") for d=1:5]...)
    b=vcat([table("E007-$d.csv") for d=1:5]...)
    @assert length(paths)==2400 && length(b)==1920
    @assert all(x->x.status=="OPTIMAL",vcat(paths,b))
    for raw in (paths,b)
        println(length(raw)," gap ",maximum(x.gap for x in raw)," violation ",maximum(x.violation for x in raw))
    end
    splitset(x)=parse(Int,x.id[end-1:end])<=12 ? "explore" : "repeat"
    a=filter(x->x.mode=="net",paths)
    sol=Dict((x.id,x.K,x.c)=>x for x in a)
    stats=map(grouped(x->(splitset(x),x.rho,Int(x.K),x.c),a)) do ((sample,rho,K,c),rs)
        (;sample,rho,K,c,ratio=mean(x.lower/252 for x in rs),tv=mean(x.tv for x in rs),
          trades=mean(x.trades for x in rs),holding=avg([x.holding for x in rs]),gross=mean(x.gross for x in rs))
    end
    writetable("E006-groups.csv",stats)
    for (group,rs) in grouped(splitset,filter(x->x.K==0 && x.c==0,a))
        loss(x,k)=sol[x.id,k,0].lower-sol[x.id,k,.25].lower
        y=[loss(x,0)-loss(x,3) for x in rs]
        println(group," K0 minus K3 cost loss range and mean ",extrema(y)," ",mean(y)," positive ",count(>(1e-7),y))
    end
    for (col,sgn) in [(:trades,1),(:holding,-1)]
        bad=[]
        for (_,rs) in grouped(x->(x.id,x.K),a), (r,s) in zip(rs,rs[2:end])
            delta=sgn*(getproperty(s,col)-getproperty(r,col))
            !ismissing(delta) && delta>1e-7 && push!(bad,(r.id,r.K,r.c,s.c,getproperty(r,col),getproperty(s,col)))
        end
        println(col," contrary pairs ",length(bad)," ",first(bad,min(2,length(bad))))
    end
    ranges=map(grouped(x->(x.id,Int(x.K),x.c,x.alpha),b)) do ((id,K,c,alpha),rs)
        z=sol[id,K,c]
        vals=Dict((x.mode,x.side)=>x for x in rs)
        @assert length(vals)==6
        inside(m)=vals[m,"inner"].lower
        outside(m)=vals[m,"outer"].upper
        gap=maximum(outside(m)-inside(m) for m in ("long","short","mintv"))
        @assert all(x->x.side=="outer" || x.margin>=0,rs)
        (;id,sample=splitset(z),rho=z.rho,K,c,alpha,minnet=-inside("short"),maxnet=inside("long"),
         width=inside("long")+inside("short"),tv=z.tv,mintv=-inside("mintv"),
         reduction=1+inside("mintv")/z.tv,outermin=-outside("short"),outermax=outside("long"),outertv=-outside("mintv"),gap)
    end
    writetable("E007-ranges.csv",ranges)
    println("largest range boundary gap ", maximum(x.gap for x in ranges))
    for ((sample,alpha),rs) in grouped(x->(x.sample,x.alpha),ranges)
        println(sample," ",alpha," N ",length(rs)," median width, median TV saving, crosses 0 ",
         (median(x.width for x in rs),median(x.reduction for x in rs),count(x->x.minnet<=0<=x.maxnet,rs)))
    end
end
summarize006()
