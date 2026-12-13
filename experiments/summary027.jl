include("tables.jl")
function check27()
    rows=vcat([table("E027-$g.csv") for g=1:4]...)
    @assert length(rows)==144
    for r in rows
        x=randn(Xoshiro(Int(r.seed)),30006)
        @assert bytes2hex(sha256(reinterpret(UInt8,x)))==r.hash
        k=Int(r.K)
        f="E027-$(r.id)-$k-$(r.alpha)-$(Int(r.metric)).bin"
        q=open(io->read!(io,zeros(30000)),joinpath(phase,f))
        @assert maximum(abs,q)<=1
        @assert minimum(sum(x[t+j+3]*q[t] for t=1:30000) for j=-k:k)>=r.alpha*r.baseH-1e-7
        @assert abs(r.metric*sum(abs,diff([0.;q;0.]))/30000-r.lower)<1e-8
    end
    stats=map(grouped(r->(Int(r.K),r.alpha),rows)) do ((k,alpha),rs)
        m=2k+1
        H=1-2/π*(asin(1/(2m-1))+(m-2)/(2m-1))
        center=2acos(1-1/m)/π
        expected=2sqrt(2H*(1-alpha)/π)
        a=filter(r->r.metric<0,rs)
        b=filter(r->r.metric>0,rs)
        low=-mean(r.lower for r in a)
        high=mean(r.lower for r in b)
        (;k,alpha,center,expected,low,high,half=(high-low)/2,ratio=(high-low)/(2expected),
          gapmin=maximum(x.gap for x in a),gapmax=maximum(x.gap for x in b))
    end
    writetable("E027-summary.csv",stats)
end
function check28()
    rows=vcat([table("E028-$g.csv") for g=1:4]...)
    @assert length(rows)==208
    fields=(:winrate,:meanwin,:meanloss,:payoff,:duration,:winT,:lossT,:tail4,:tail16,:tail64,:top20,:top5,:signed)
    stats=map(grouped(r->(Int(r.K),parse(Int,r.id[end-1:end])<=8 ? "first" : "repeat"),rows)) do ((k,sample),rs)
        (;k,sample,(f=>avg([getproperty(x,f) for x in rs]) for f in fields)...,top80=count(x->x.top20>=.8,rs))
    end
    writetable("E028-summary.csv",stats)
end
check27()
check28()
