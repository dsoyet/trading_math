include("phase3.jl")
include("read3.jl")
const actions149=((0,1),(0,3),(2,1),(2,3))
const scale149=1<<40
p149(k,i,w)=w==0 ? (k==1 || i==1 ? 2 : 6) : (k==1 || i==1 ? 1 : 2)
function rates149(k,z)
    (w,l),(u,m)=actions149[z[1]],actions149[z[2]]
    a=p149(k,1,w)
    b=p149(k,2,u)
    R=((16-b)*(16-2a)*l+a*(16-2b)*m)//(16*((16-b)*(w+l)+a*(u+m)))
    lo=1<<32
    hi=32lo
    while hi-lo>1
        h=(lo+hi)÷2
        y=big(h)//(1<<32)
        A=(16-a)/y^l
        B=a*y^l
        C=(16-b)/y^m
        D=b*y^m
        if A<=16 && D<=16 && (16-A)*(16-D)>=B*C
            lo=h
        else
            hi=h
        end
    end
    (;k,z=10z[1]+z[2],num=numerator(R),den=denominator(R),lo,hi)
end
function tree149(k,B,n,z,i=1,e=0,peak=0)
    best=0
    for a=1:4
        z[i] in (0,a) || continue
        w,l=actions149[a]
        h=n-w-l
        h<0 && continue
        total=0
        ok=true
        for s in (1,-1)
            y=e
            top=peak
            for _=1:l
                y+=s
                top=max(y,top)
                ok &= top-y<=B
            end
            ok || break
            p=p149(k,i,w)
            total+=(s==1 ? 16-p : p)*(s*l*16^h+tree149(k,B,h,z,s==1 ? 1 : 2,y,top))
        end
        ok && (best=max(best,total*16^(w+l-1)))
    end
    best
end
function dp149(k,B,ns,z)
    a=zeros(Int,2,B+1,6)
    ans=Int[]
    for n=1:last(ns)
        for i=1:2,D=0:B
            best=0
            for j=1:4
                z[i] in (0,j) || continue
                w,l=actions149[j]
                h=n-w-l
                (h<0 || D+l>B) && continue
                p=p149(k,i,w)
                r=mod(h,6)+1
                t=(16-p)*(scale149*l+a[1,max(D-l,0)+1,r])+p*(a[2,D+l+1,r]-scale149*l)
                best=max(best,fld(t,16))
            end
            a[i,D+1,mod(n,6)+1]=best
        end
        n in ns && push!(ans,a[1,1,mod(n,6)+1])
    end
    ans
end
function run149()
    rates=NamedTuple[]
    rows=NamedTuple[]
    ns=(256,4096,65536)
    zs=[(i,j) for i=1:4 for j=1:4]
    for k=1:2
        a=rates149.(k,zs)
        append!(rates,a)
        fast=argmax([t.num//t.den for t in a])
        safe=argmax([t.lo for t in a])
        @assert count(t->t.hi>a[safe].lo,a)==1
        for B=1:6,z in [(0,0);zs]
            for (n,v) in enumerate(dp149(k,B,1:7,z))
                @assert v==tree149(k,B,n,z)*(scale149÷16^n)
            end
        end
        for B in (3,4,6,8,12,20)
            now()+Second(5)<limit3 || error("deadline")
            full=dp149(k,B,ns,(0,0))
            val=[dp149(k,B,ns,z) for z in zs]
            for (j,n) in enumerate(ns)
                fixed=maximum(t[j] for t in val)
                @assert fixed<=full[j]
                push!(rows,(;k,B,n,lo=full[j],hi=full[j]+n,fixed,fast=val[fast][j],safe=val[safe][j],status="BOUNDED"))
            end
        end
        println((a[fast],a[safe]))
    end
    write3("E149-rates.csv",rates)
    write3("E149.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run149()
