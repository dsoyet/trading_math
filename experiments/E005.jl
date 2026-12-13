include("../src/data.jl")
include("../src/solve.jl")
include("../src/features.jl")
using Dates
const dest=joinpath(out,"phase2","E005")
const stop=DateTime(2026,12,14,4,0)
const header="id,K,n,scale,status,lower,upper,gap,violation,seconds,capture,original,net,gross,tv,holding,flat,concentration,dd,winrate,payoff,winlength,losslength,flip,lag1,abslag,halfshift,drift,kurt,rho,signloss,signL1,lambdaL1,Tpred,Rpred"
function runone(id,r,k,rho)
    n=length(r)-2k
    scale=mean(abs,r[k+1:k+n])
    @assert scale>0
    x=r./scale
    core=x[k+1:k+n]
    if k==0
        tm=@timed analytic(x)
        q=tm.value.q
        λ=[1.]
        status="ANALYTIC"
        lo=dot(q,x)
        hi=tm.value.v
        viol=0.
        sec=tm.time
    else
        a=robust(x,k)
        q,λ,status,lo,hi,viol,sec=a.q,a.λ,a.status,a.lower,a.upper,a.violation,a.seconds
    end
    f=features(x,q)
    @assert abs(f.optimal-lo)<1e-7 && maximum(abs,q)<=1
    lag(v)=cor(v[1:end-1],v[2:end])
    flip=mean(q[1:end-1].*q[2:end].< -1e-8)
    ab=abs.(core)
    half=abs(mean(ab[1:n÷2])-mean(ab[n÷2+1:end]))
    kurt=mean((core.-mean(core)).^4)/var(core;corrected=false)^2
    theory=if ismissing(rho)
        (missing,missing,missing,missing,missing)
    else
        w=fill(1-rho,2k+1)
        w[1]=w[end]=1.
        w./=sum(w)
        cand=[sign(dot(w,view(x,t:t+2k))) for t=1:n]
        D=1+rho+2k*(1-rho)
        corr=k==0 ? rho : 1-(1-rho)/D
        ((lo-minimum(spectrum(x,cand)))/n,mean(abs,q-cand),sum(abs,w-λ),π/acos(corr),sqrt((1+rho)/D))
    end
    atomic(io->write(io,q,λ),joinpath(dest,"$id-$k.bin"))
    join((id,k,n,scale,status,lo,hi,abs(hi-lo),viol,sec,f.capture,f.original,f.directional,
         f.gross,f.turnover,f.holding,f.flat,f.concentration,f.drawdown,f.winrate,f.payoff,
         f.winning_duration,f.losing_duration,flip,lag(core),lag(ab),half,abs(mean(core)),kurt,rho,theory...),',')
end
function batch(d)
    @assert d in 1:6
    mkpath(dest)
    p=joinpath(dest,"D00$d.csv")
    lines=isfile(p) ? readlines(p) : [header]
    @assert first(lines)==header
    meta=readlines(joinpath(data,"index.csv"))
    for k in (0,1,3,10,20), i=1:100
        now()<stop || return
        id="D00$d-"*lpad(i,3,'0')
        any(startswith("$id,$k,"),lines) && continue
        r=window(sample(id),10000,k)
        rho=d==1 ? 0. : d in (3,4) ? parse(Float64,split(meta[(d-1)*100+i+1],',')[3]) : missing
        push!(lines,runone(id,r,k,rho))
        atomic(io->foreach(s->println(io,s),lines),p)
        if i%20==0
            println(now()," ",id," ",k)
            flush(stdout)
        end
    end
end
batch(parse(Int,only(ARGS)))
