include("human_common.jl")
include("../src/ddcert.jl")
function four(x,w,H)
    g=[dot(w,view(x,t:t+2)) for t=1:length(x)-2]
    r=x[2:end-1]
    n=length(r)
    reward=zeros(n)
    dp=zeros(n+1)
    for t=2:n-2
        d=sign(r[t+1])
        A=-d*r[t-1]; b=-d*r[t]
        if -d*x[t-1]>=H && A>=H && 0<b<H && d*r[t+1]>=H && d*r[t+2]>=0 && d*x[t+4]>=0
            a=(H-b)/A
            a*d*r[t+1]+d*r[t+2]+d*x[t+4]>=H || continue
            gamma=d*g[t+1]-b/A*d*g[t]
            reward[t]=max(0.,min(-d*g[t-1],a*d*g[t],gamma*(1-H/(A+b)),d*g[t+2]))
        end
    end
    for t=2:n-2
        dp[t+3]=max(dp[t+2],dp[t-1]+reward[t])
    end
    t=n-2
    hits=Int[]
    while t>=2
        if dp[t+3]>dp[t+2]
            push!(hits,t)
            t-=4
        else
            t-=1
        end
    end
    @assert abs(sum(reward[hits])-last(dp))<1e-8 && all(diff(reverse(hits)).>=4)
    (;reward,hits=reverse(hits),gap=last(dp))
end
function main40(g)
    path=joinpath(dest,"E040-$g.csv")
    lines=isfile(path) ? readlines(path) : ["i,seed,hash,n,H,status,lo,hi,gap,seconds,violation,left,center,right,events,disjoint,noAddUpper,costLower,forced99,indices"]
    for i=g:4:32
        seed=2210000+i
        x=randn(Xoshiro(seed),2050)
        hash=bytes2hex(sha256(reinterpret(UInt8,x)))
        for H in (.5,1.)
            key="$i,$seed,$hash,2048,$H,"
            any(startswith(key),lines) && continue
            now()<deadline || return
            a=ddcheck(x,1,0.,-1:1;amount=H,fee=0.,ipm=true)
            t=four(x,a.weights,H)
            q=a.q
            @assert a.hi-a.lo<1e-6
            for z in findall(>(1e-6),t.reward)
                d=sign(x[z+2])
                @assert d*q[z-1]<0 && 0<d*q[z]<d*q[z+1] && q[z]*x[z+1]<0
            end
            up=a.hi-t.gap
            atomic(io->write(io,q),joinpath(dest,"E040-$i-$H.bin"))
            push!(lines,key*join((a.status,a.lo,a.hi,a.hi-a.lo,a.sec,a.violation,a.weights...,count(>(0),t.reward),
                length(t.hits),up,max(0.,1-up/a.lo),up<.99*a.lo-1e-6,join(t.hits,":")),','))
            savepoint(path,lines)
            println(now()," ",i," ",H," ",t.gap)
            flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main40(parse(Int,only(ARGS)))
