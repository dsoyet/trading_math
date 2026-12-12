include("../src/data.jl")
function simulate(d,i)
    j=cld(i,20)
    a=(zeros(5),[.01,.025,.05,.1,.2],[.05,.1,.2,.4,.8],
       -[.05,.1,.2,.4,.8],[.5,.7,.85,.95,.99],[3,4,5,8,16])[d][j]
    seed=2026121300+1000*d+i
    rng=Xoshiro(seed)
    r=randn(rng,12000)
    if d==2
        r .+= a
    elseif d in (3,4)
        prev=randn(rng)
        for t in eachindex(r)
            prev=r[t]=a*prev+sqrt(1-a*a)*r[t]
        end
    elseif d==5
        h=1.
        for t=-9999:12000
            x=sqrt(h)*(t<=0 ? randn(rng) : r[t])
            h=1-a+.06*x^2+(a-.06)*h
            t>0 && (r[t]=x)
        end
    elseif d==6
        for t in eachindex(r)
            r[t]*=sqrt((a-2)/sum(randn(rng)^2 for _=1:Int(a)))
        end
    end
    r,a,seed
end
mkpath(data)
idx=joinpath(data,"index.csv")
frozen=isfile(idx)
lines=["id,source,parameter,seed,n,pad,sha256"]
stats=["id,mean,var,lag1,square_lag1,tail3"]
for d=1:6, i=1:100
    id="D00$d-"*lpad(i,3,'0')
    r,a,seed=simulate(d,i)
    file=joinpath(data,id*".bin")
    buf=IOBuffer()
    write(buf,[0.;cumsum(r)],r)
    bytes=take!(buf)
    if !frozen && !isfile(file)
        atomic(io->write(io,bytes),file)
    end
    hash=bytes2hex(sha256(bytes))
    @assert digest(file)==hash && all(isfinite,r)
    push!(lines,"$id,synthetic,$a,$seed,10000,1000,$hash")
    x=r[1001:11000]
    lag(v)=cor(v[1:end-1],v[2:end])
    push!(stats,join((id,mean(x),var(x),lag(x),lag(x.^2),mean(abs.(x).>3)),','))
end
frozen || atomic(io->foreach(s->println(io,s),lines),idx)
@assert readlines(idx)==lines
atomic(io->foreach(s->println(io,s),stats),joinpath(out,"E001.csv"))
println(digest(idx))
