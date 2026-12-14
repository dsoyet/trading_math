include("phase3.jl")
include("read3.jl")
function verify49(a)
    (;i,b,K,seed,U,L,trace,pred)=a
    @assert seed==2710000+i && a.status=="OPTIMAL" && a.violation<=1e-7 && a.seconds>=0
    r=randn(Xoshiro(seed),8200)[5-K:4+b+K]
    @assert a.sha==hash3(r)
    m=2K+1
    w=parse.(Float64,split(a.w,':'))
    @assert length(w)==m && minimum(w)>=0 && abs(sum(w)-1)<1e-12
    q=[sign(sum(r[t+j-1]*w[j] for j=1:m)) for t=1:b]
    for s in split(a.corrections,'|';keepempty=false)
        t,x=split(s,':')
        q[parse(Int,t)]=parse(Float64,x)
    end
    @assert maximum(abs,q)<=1
    X=hcat((r[j:b+j-1] for j=1:m)...)
    y=vec(sum(X;dims=2))./m
    p=X'*sign.(y)
    e=maximum(abs.([sum(abs,y)-U,minimum(p)-L,sum(abs2,p.-U)/b-trace,trace/(2sqrt(2m/pi))-pred,
        minimum(X'*q)-a.lower,sum(abs,X*w)-a.upper,a.lower-a.v,a.upper-a.v,a.err]))
    @assert e<1e-6 (a.i,a.b,K,e)
    (;i,b,K,batch=i<=256 ? 1 : 2,gap=U-a.v,loss=(a.v-L)/sqrt(b),trace,pred,e,
        mixerr=norm(sqrt(b)*(w.-1/m)+(p.-U)/sqrt(b)/sqrt(2m/pi)))
end
function summary49()
    rows=verify49.(vcat([rows3("E049-$g.csv") for g=1:8]...))
    @assert length(rows)==512*9 && Set((r.i,r.b,r.K) for r in rows)==Set(Iterators.product(1:512,(128,1024,8192),(1,2,4)))
    h(x)=x*asin(x)+min(x,1-x)^2/sqrt(1-x^2)
    out49=NamedTuple[]
    for ((batch,K,b),rs) in groups3(r->(r.batch,r.K,r.b),rows)
        m=2K+1
        tr0=m-1-4/pi*sum(h(j/m) for j=1:m-1)
        C=tr0/(2sqrt(2m/pi))
        avg(f)=mean(f,rs)
        se(f)=std(f.(rs))/sqrt(length(rs))
        push!(out49,(;batch,K,b,tr0,C,gap=avg(r->r.gap),se=se(r->r.gap),loss=avg(r->r.loss),lossSE=se(r->r.loss),
            trace=avg(r->r.trace),traceSE=se(r->r.trace),rmse=sqrt(avg(r->(r.pred-r.gap)^2)),mix=avg(r->r.mixerr),err=maximum(r->r.e,rs)))
    end
    out49
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary049.csv",summary49())
