include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
function valley(k,l,j)
    m=2k+1
    w=26m+1
    valleys=12m .+ 1 .+ (0:l-1).*w
    p=[mod(17i^2+31i+13j,83)-41 for i=1:w*l]
    for a in valleys
        p[a:a+2m].-=10^6
        p[a+m-1]+=100
        p[a+m+1]+=150
    end
    B=ticketbook(diff(p),k,timing(k,:independent),1000)
    z=ticketsolve(B)
    # suffix recurrence with every exit, including nonpositive tickets
    n=B.n
    v=zeros(Int,n+m)
    cnt=ones(BigInt,n+m)
    for a=n-m:-1:0
        v[a+1],cnt[a+1]=v[a+2],cnt[a+2]
        for b=a+m:n,d in (-1,1)
            y=minimum(d*(p[b+i]-p[a+h]) for i=1:m,h=1:m)-2000+v[b+m]
            if y>v[a+1]
                v[a+1],cnt[a+1]=y,cnt[b+m]
            elseif y==v[a+1]
                cnt[a+1]+=cnt[b+m]
            end
        end
    end
    @assert z.v==v[1] && cnt[1]>=4^l
    for code=0:4^l-1
        ts=[(t.a,t.b,t.side) for t in z.ts]
        for (i,r) in enumerate(valleys)
            ix=only(findall(t->t[3]==-1 && r<=t[2]+1<=r+m+1,ts))
            a,b,d=ts[ix]
            u,h,s=ts[ix+1]
            @assert s==1 && r<=u+1<=r+m+1
            c=(code>>2(i-1))&3
            ts[ix]=(a,r-1+(c&1),d)
            ts[ix+1]=(r-1+m+(c>>1),h,s)
        end
        @assert all(0<=a<=b-m<=n-m for (a,b,d) in ts)
        @assert all(ts[i][2]+2k<=ts[i+1][1] for i=1:length(ts)-1)
        @assert sum(minimum(d*(p[b+i]-p[a+h]) for i=1:m,h=1:m)-2000 for (a,b,d) in ts)==v[1]
    end
    (;k,l,j,V=v[1],count=cnt[1],checked=4^l)
end
function check60()
    rows=NamedTuple[]
    for h in (1,8,24),s in (-1,1)
        b=2^h
        g=[(profit=4b*x+(-2b+s)*y-b*(abs(x)+abs(x-y)+abs(y)),x,y) for x=-1:1 for y=-1:1]
        v=maximum(t->t.profit,g)
        a=only(filter(t->t.profit==v,g))
        @assert a.x==1 && a.y==min(0,s)
        for r in (900,950,990,999)
            push!(rows,(;h,s,b,Vscaled=v,y=a.y,r,count=count(t->1000t.profit>=r*v,g)))
        end
    end
    write3("E060-switch.csv",rows)
    out60=NamedTuple[]
    for k=1:3,l=1:4,j=0:3
        now()<limit3 || return
        push!(out60,valley(k,l,j))
    end
    write3("E060.csv",out60)
end
check60()
