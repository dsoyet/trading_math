include("E178.jl")
const modes180=(:A,:B,:C,:D,:E,:U,:mono,:no128,:noCut,:skipDown,:skipUp,:actual,:price,:time,:dual,:speed)
const ac180=accounts174
const ks180=0:8:64
const kinds180=(:joint,:ind,:learn,:cut,:restore,:turn)
const main180=(0,512,640,768,1024,1280)
const old180=(0,256,512,768,1024,1280)
const bit180(i)=1<<(i-1)
function knots180(name,s,v)
    if name==:shock
        return (0,512,640+v,768,1024,1280),(0,40,s==1 ? 8 : 44,68,76,84)
    end
    y=name==:wave ? wave174 : name==:rally ? (0,18,30,42,54,66) :
      name==:fork ? ((0,18,4,24,8,34),(0,18,4,-8,-20,-32),(0,18,30,42,54,66))[s] :
      name==:dip ? (0,-16,-6,12,22,32) : (0,18,4,24,8,34)
    old180,y
end
function price180(t,p,y)
    t<=0 && return y[1]
    t>=1280 && return y[6]
    i=1
    while p[i+1]<t
        i+=1
    end
    y[i]+fld((y[i+1]-y[i])*(t-p[i]),p[i+1]-p[i])
end
function offsets180(h,k)
    k==0 && return [ntuple(i->0,6)]
    h in (:joint,:turn) && return [ntuple(i->d,6) for d in -k:k]
    r=ntuple(i->h in (:cut,:restore) && i in (1,6) ? 0 : k,6)
    vec(collect(Iterators.product((a==0 ? (0,) : (-a,0,a) for a in r)...)))
end
function roles180(q)
    seen=false
    ntuple(6) do i
        i in (1,6) && return 0
        if q[i]<q[i-1]
            seen=true
            return 1
        end
        seen && q[i]>q[i-1] ? 2 : 0
    end
end
function flags180(q,y,s)
    a,b,c,d,e=q
    m=mask174(q,y)
    fall=false
    norestore=restore=true
    high=0
    for x in q
        if fall && x>high
            restore=false
        end
        high=max(x,high)
        x<high && (fall=true)
    end
    for i in 2:5
        q[i]>q[i-1] && q[i-1]<maximum(q[1:i-1]) && (norestore=false)
    end
    avoid=!(a>b<c)
    flags=(m[1],m[8],norestore,restore,m[6],true,issorted(q),avoid,a<=b,
           avoid || s!=1,avoid || s!=2,true,m[2],m[3],m[4],m[5])
    sum(bit180(i)*flags[i] for i in eachindex(flags))
end
struct Scene180
    side::Int
    turn::Int
    d::NTuple{6,Int}
    time::NTuple{6,Int}
    y::NTuple{6,Int}
    gates::NTuple{5,Int}
    quoteNow::Int
end
function scenarios180(name,h,k)
    clock=name==:shock ? main180 : old180
    update=(clock[2]+clock[3])÷2
    rows=Scene180[]
    for s in 1:(name==:shock ? 2 : name==:fork ? 3 : 1),d in offsets180(h,k)
        v=h==:turn ? d[1] : 0
        p,y=knots180(name,s,v)
        push!(rows,Scene180(s,v,h==:turn ? ntuple(i->0,6) : d,p,y,
            ntuple(i->price180(clock[i]-k,p,y),5),price180(update,p,y)))
    end
    rows
end
function times180(q,r,s,clock,h)
    first=something(findfirst(!iszero,q),6)
    ntuple(6) do i
        active=h==:cut ? r[i]==1 : h==:restore ? r[i]==2 : true
        clock[i]+(h==:learn ? div(s.d[i],2^max(0,i-first)) : active*s.d[i])
    end
end
# Prices at fills and any intervening extremum suffice on monotone arcs.
struct Path180
    g::Int
    low::Int
    b::Int
    mask::Int
end
fillmarks180(s,t)=ntuple(i->price180(t[i],s.time,s.y),5)
function cash180(q,s,t,mask)
    g=low=peak=b=old=0
    for i in 1:6
        x=i==6 ? 0 : q[i]
        g-=abs(x-old)
        low=min(low,g)
        b=min(b,5g-4peak)
        old=x
        (i==6 || x==0) && continue
        entry=price180(t[i],s.time,s.y)
        z=g-x*entry
        for j in 2:5
            if t[i]<s.time[j]<t[i+1]
                v=z+x*s.y[j]
                peak=max(peak,v)
                low=min(low,v)
                b=min(b,5v-4peak)
            end
        end
        g=z+x*price180(t[i+1],s.time,s.y)
        peak=max(peak,g)
        low=min(low,g)
        b=min(b,5g-4peak)
    end
    if q[1]>q[2]<q[3] && t[3]-t[2]<=128
        mask &= ~bit180(12)
    end
    Path180(g,low,b,mask)
end
function dd180(q,s,t,a)
    _,e,m=a
    n,d=m-e,m
    old=0
    for i in 1:6
        x=i==6 ? 0 : q[i]
        e-=abs(old-x)
        old=x
        if (m-e)*d>n*m
            n,d=m-e,m
        end
        i==6 && break
        z=e-x*price180(t[i],s.time,s.y)
        for j in 2:6
            if j==6 || t[i]<s.time[j]<t[i+1]
                e=z+x*(j==6 ? price180(t[i+1],s.time,s.y) : s.y[j])
                m=max(m,e)
                if (m-e)*d>n*m
                    n,d=m-e,m
                end
            end
        end
    end
    n//d
end
const high180=Path180(bad174,0,0,typemax(Int))
merge180(x,y)=Path180(min(x.g,y.g),min(x.low,y.low),min(x.b,y.b),x.mask & y.mask)
ok180(x,a)=a[1]==:U || (a[1]==:R ? a[2]+x.low>=160 : a[2]+x.low>=4a[3]÷5 && a[2]+x.b>=0)
const fee180=[q[1]+sum(abs(q[i]-q[i-1]) for i in 2:5)+q[5] for q in plans174]
rank180(v,j)=(v,-fee180[j],-sum(plans174[j]),-j)
