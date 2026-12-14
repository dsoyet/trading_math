include("phase3.jl")
include("read3.jl")
const Q95=big(10)^14
function directed95(f,x,mode)
    setrounding(BigFloat,mode) do
        y=BigFloat(x)
        exact=Rational{BigInt}(y)
        @assert mode==RoundUp ? exact>=x : exact<=x
        Rational{BigInt}(f(y))
    end
end
logup95(x)=directed95(log,x,RoundUp)
logdown95(x)=directed95(log,x,RoundDown)
expup95(x)=directed95(exp,x,RoundUp)
klup95(z,t)=z*logup95(z/t)+(1-z)*logup95((1-z)/(1-t))
G95(a,l)=a*(a^l+3/a^l)/4
function root95(f,lo,hi)
    @assert f(lo)<0<f(hi)
    for _=1:70
        mid=(lo+hi)/2
        if f(mid)<0
            lo=mid
        else
            hi=mid
        end
    end
    (lo+hi)/2
end
function candidate95(u,w,t)
    b=1/log(9/8)
    function point(s)
        a=root95(y->(1-t)*G95(y,u)^s+t*G95(y,w)^s-1,1.0001,2.)
        z=t*G95(a,w)^s
        bad(l)=1/(1+3/a^(2l))
        r=bad(u)
        v=bad(w)
        h=b/(1+(1-z)*u*(2r-1)+z*w*(2v-1))
        total=b*log(a)-(1-s)*h*((1-z)*log(G95(a,u))+z*log(G95(a,w)))
        (;a,z,r,v,h,total)
    end
    s=root95(y->1-point(y).total,1e-5,1.)
    independent=point(1.).a
    y=point(s)
    x=point(s+1e-6)
    fixed(z)=round(Int,z*1e14)
    (;left=fixed(independent)-100,right=fixed(independent)+100,s=fixed(s),base=fixed(y.a)-100,
        h=fixed(x.h)+10000,z=fixed(x.z),r=fixed(x.r),v=fixed(x.v))
end
function check95(u,w,t,p)
    left,right,s,a,h,z,r,v=map(k->big(k)//Q95,values(p))
    @assert 1<left<right && 1<a && 0<s<1 && h>0 && all(x->0<x<1,(z,r,v))
    M(y)=(1-t)*G95(y,u)+t*G95(y,w)
    @assert M(left)<1<M(right)
    bmin=inv(logup95(big(9)//8))
    bmax=inv(logdown95(big(9)//8))
    @assert (1-t)*expup95(s*logup95(G95(a,u)))+t*expup95(s*logup95(G95(a,w)))<=1
    imin=s*(bmin*logdown95(a)-1)/(1-s)
    @assert h*(1+(1-z)*u*(2r-1)+z*w*(2v-1))>bmax
    imax=h*klup95(z,t)
    @assert imax+h*((1-z)*klup95(r,big(1)//4)+z*klup95(v,big(1)//4))<1
    elo=1-bmax*logup95(right)
    ehi=1-bmin*logdown95(left)
    @assert 0<elo<ehi<1-imax<=1-imin<1
    (;elo=floor(Int,10^10*elo),ehi=ceil(Int,10^10*ehi),
        flo=floor(Int,10^10*(1-imax)),fhi=ceil(Int,10^10*(1-imin)))
end
function run95()
    setprecision(BigFloat,256) do
        rows=NamedTuple[]
        for (u,w,l,n) in ((6,7,6,11),(5,18,1,48))
            p=candidate95(u,w,l/n)
            bounds=check95(u,w,big(l)//n,p)
            push!(rows,(;u,w,l,n,p...,bounds...,status="BOUNDED"))
            println(last(rows))
        end
        write3("E095.csv",rows)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run95()
