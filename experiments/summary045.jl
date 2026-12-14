include("phase3.jl")
include("read3.jl")
function audit45(r)
    n=r.n
    x=d023(r.i,r.rho,n)
    @assert hash3(x)==r.hash && r.status==r.plusStatus==r.minusStatus=="OPTIMAL"
    profit(q)=[sum(q[t]*x[t+j] for t=1:n) for j=0:2]
    mix(w)=[sum(w[j]*x[t+j-1] for j=1:3) for t=1:n]
    open(joinpath(phase3,r.wfile)) do io
        q,w,p,u,b,v=[read!(io,zeros(k)) for k in (n,3,n,3,n,3)]
        @assert eof(io) && minimum([w;u;v])>=0 && abs(sum(w)-1)<1e-12
        @assert maximum(abs,[q;p;b])<=1 && abs(minimum(profit(q))-r.Vlo)<1e-7
        g=abs.(mix(w))
        @assert abs(sum(g)-r.Vhi)<1e-7 && abs(r.Vhi-r.Vlo)<1e-6
        for (z,m,sg,lo,hi) in ((p,u,1,r.maxNetLo,r.maxNetHi),(b,v,-1,-r.minNetHi,-r.minNetLo))
            @assert minimum(profit(z))>=r.alpha*r.Vhi
            @assert abs(sg*mean(z)-lo)<1e-9
            @assert abs(sum(abs,mix(m).+sg/n)-r.alpha*sum(m)*min(r.Vlo,r.Vhi)-hi)<1e-8
        end
        @assert abs(mean(abs.(p-b))-r.diamLo)<1e-9 && r.diamHi+1e-7>=r.diamLo
        # Check the supporting inequality directly at the critical order statistic.
        z=sort(g)[clamp(ceil(Int,r.diamHi*n/2-1e-8),1,n)]
        @assert z*r.diamHi*n/2+1e-6>=sum(max(t,z) for t in g)-r.alpha*minimum((r.Vlo,r.Vhi)) || r.diamHi==2
    end
end
function main45()
    rows=vcat([rows3("E045-$g.csv") for g=1:4]...)
    @assert length(rows)==length(Set((a.i,a.n,a.rho,a.alpha) for a in rows))==576
    foreach(audit45,rows)
    data=map(groups3(x->(x.i<=12 ? 1 : 2,x.n,x.rho,x.alpha),rows)) do ((batch,n,rho,alpha),rs)
        @assert length(rs)==12
        (;batch,n,rho,alpha,R=mean(x.R for x in rs),net=mean(x.maxNetLo-x.minNetHi for x in rs),
          diamLo=mean(x.diamLo for x in rs),diamHi=mean(x.diamHi for x in rs),
          radLo=mean(x.radiusLo for x in rs),radHi=mean(x.radiusHi for x in rs),
          maxGap=maximum(x.netGap for x in rs),minSlack=minimum(x.slack for x in rs))
    end
    write3("summary045.csv",data)
    println("maxErr, max net gap, min slack ",(maximum(x.baseErr for x in rows),maximum(x.netGap for x in rows),minimum(x.slack for x in rows)))
end
main45()
