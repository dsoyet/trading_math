include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/errorgraph.jl")
function d045(L)
    p=[10,8,3,-3,-8,-10,-8,-3,3,8]
    [10L<t<=11L ? (-1)^t : p[mod1(t,10)] for t=-1:21L+2]
end
function audit69(r)
    (;L,s,execution)=r
    x=d045(L)
    n=21L
    q=parse.(Float64,split(r.q,':'))
    @assert maximum(abs,q)<=1 && length(q)==n
    dp=zeros(5,s+1)

    for t=n:-1:1
        h=fill(Inf,5,s+1)
        for i=1:5,j=max(1,i-1):min(5,i+1),a=1:s+1
            t==1 && execution==0 && i!=j && continue
            b=a+(i!=j)
            b>s+1 && continue
            g=execution==0 ? x[t+j-1] : sum(view(x,t+i-1:t+j-1))
            h[i,a]=min(h[i,a],dp[j,b]+g*q[t])
        end
        dp=h
    end
    G=clocks(x,2;execution=execution==1,speed=1,changes=s)
    bal=zeros(length(G.first))
    mix=zeros(n)
    for z in split(r.flow,'|')
        k,f=split(z,':')
        e=G.arcs[parse(Int,k)]
        w=parse(Float64,f)
        @assert w>=-1e-8
        bal[e.a]+=w
        bal[e.b]-=w
        e.t>0 && (mix[e.t]+=w*e.g)
    end
    bal[1]-=1
    bal[end]+=1
    @assert maximum(abs,bal)<1e-7 && abs(sum(abs,mix)-r.hi)<1e-6
    @assert abs(minimum(dp[:,1])-r.lo)<1e-6 && abs(r.hi-r.lo)<1e-6
end
function run69()
    data=NamedTuple[]
    for L in (10,20,40,80),execution=0:1,s in (0,1,2,4)
        now()<limit3 || return
        x=d045(L)
        W=sum(abs,x[1:end-4]+x[5:end])/2
        G=clocks(x,2;execution=execution==1,speed=1,changes=s)
        z=graphlp(G,0.)
        flow=join(("$t:$v" for (t,v) in enumerate(z.w) if v!=0),'|')
        r=(;L,s,execution,W,z.lo,z.hi,loss=W-z.lo,z.sec,z.status,q=join(z.q,':'),flow)
        audit69(r)
        push!(data,r)
    end
    write3("E069.csv",data)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run69()
