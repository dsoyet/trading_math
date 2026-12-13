include("tables.jl")
function summarize()
    risk=vcat([table("E010-$g.csv") for g=1:5]...)
    checks=vcat([table("E014-$g.csv") for g=1:5]...)
    base=Dict((x.id,x.K)=>x for g=1:5 for x in table("E006-$g.csv") if x.mode=="net" && x.c==.05)
    @assert length(risk)==length(checks)==3240
    for (x,y) in zip(risk,checks)
        @assert (x.id,x.K,x.variant,x.scope)==(y.id,y.K,y.dd,y.scope)
        @assert x.status==y.status=="OPTIMAL" && abs(x.lo-y.lo)<1e-5 && abs(y.hi-y.lo)<1e-5
    end
    println("E010 E014 gap, violation, value difference, time")
    for rs in (risk,checks)
        println(maximum(x.gap for x in rs)," ",maximum(x.violation for x in rs))
    end
    println(maximum(abs(x.prior_minus_lo) for x in checks)," ",sum(x.seconds for x in checks))
    result=map(grouped(x->(Int(x.K),x.variant,x.scope),filter(x->!startswith(x.scope,"skip"),risk))) do ((K,dd,scope),rs)
        ref(x)=base[x.id,x.K]
        loss=[1-x.lo/ref(x).lower for x in rs]
        @assert minimum(loss)>-1e-6
        (;K,dd,scope,N=length(rs),meanloss=mean(loss),medianloss=median(loss),
        passall=count(x->x.passed==2K+1,rs),meddd=median(x.ddmax for x in rs),
        tvchange=mean(x.tv-ref(x).tv for x in rs),tvup=count(x->x.tv>ref(x).tv+1e-6,rs),
        exposurechange=mean(x.gross-ref(x).gross for x in rs),holdchange=avg([x.holding-ref(x).holding for x in rs]))
    end
    writetable("E010-groups.csv",result)
    rr=map(grouped(x->x.id,filter(x->x.K==1 && x.variant==.05,risk))) do (id,rs)
        a=only(filter(x->x.scope=="all",rs))
        b=only(filter(x->x.scope=="original",rs))
        c=argmax(x->x.lo,filter(x->startswith(x.scope,"skip"),rs))
        @assert c.lo>=a.lo-1e-6 && b.lo>=a.lo-1e-6
        (;id,all=a.lo,original=b.lo,twothirds=c.lo,mask=c.scope,ref=base[id,1].lower)
    end
    writetable("E010-coverage.csv",rr)
    println("2/3 relative loss ",mean(1-x.twothirds/x.ref for x in rr)," higher/lower than original ",count(x->x.twothirds>x.original+1e-6,rr)," ",count(x->x.twothirds<x.original-1e-6,rr))
    p=table("E011.csv")
    @assert length(p)==100
    groups=map(grouped(x->(x.variant,x.scope),p)) do ((variant,scope),rs)
        losses=[1-max(0,x.lo)/base[x.id,3].lower for x in rs]
        bestloss=[max(0,1-x.hi/base[x.id,3].lower) for x in rs]
        (;variant,scope,optimal=count(x->x.status=="OPTIMAL",rs),minloss=mean(bestloss),maxloss=mean(losses),active=count(>(1e-7),bestloss),passall=count(x->x.passed==7,rs))
    end
    writetable("E011-groups.csv",groups)
    prof=table("E012.csv")
    retry=table("E012-retry.csv")
    p12=[x.status=="OPTIMAL" ? x : only(filter(y->x.id==y.id && x.variant==y.variant,retry)) for x in prof]
    @assert length(p12)==180 && all(x->x.status=="OPTIMAL",p12)
    means=map(grouped(x->(Int(x.K),x.variant),p12)) do ((K,variant),rs)
        (;K,variant,profit=mean(x.lo for x in rs),trades=mean(x.trades for x in rs),
         holding=avg([x.holding for x in rs]),tv=mean(x.tv for x in rs),gross=mean(x.gross for x in rs),
         meddd=median(x.ddmax for x in rs),gap=maximum(x.gap for x in rs))
    end
    writetable("E012-groups.csv",means)
    for K in (0,1,3)
        subset=filter(x->x.K==K,p12)
        v(id,tag)=only(filter(x->x.id==id && x.variant==tag,subset)).lo
        println("K ",K," equal L2 and L1 ",count(x->x.variant=="L1" && abs(x.lo-v(x.id,"L2"))<=1e-6,subset))
    end
end
summarize()
