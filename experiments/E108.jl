include("E105.jl")
sub108(x,y)=(x[1]-y[2],x[2]-y[1])
add108(x,y)=(x[1]+y[1],x[2]+y[2])
mul108(x,y)=extrema(a*b for a in x for b in y)
function point108(l,s,e)
    a=big(21)//16
    d=max(9-s,0)//big(1024)
    p=(128+8*(10-s))//big(1024)+d*e
    g=a^(1+l)-a^(1-l)
    h=((1-2p)*l-1)/s
    f=bounds105((;l,s,p),42)
    dh=-2d*l/s
    df=d*g/(a^(1-l)+p*g)/s
    (;h,f,dh,df)
end
function data108(l,s,x,y)
    a=point108(l,s,x)
    b=point108(l,s,y)
    (;h=(b.h,a.h),f=(a.f[1],b.f[2]),dh=(a.dh,a.dh),df=(b.df,a.df))
end
function gap108(i,j,k)
    p=sub108(i.h,k.h)
    q=sub108(j.f,i.f)
    r=sub108(j.h,i.h)
    s=sub108(k.f,i.f)
    dp=sub108(i.dh,k.dh)
    dq=sub108(j.df,i.df)
    dr=sub108(j.dh,i.dh)
    ds=sub108(k.df,i.df)
    g=add108(mul108(p,q),mul108(r,s))
    v=add108(add108(mul108(dp,q),mul108(p,dq)),add108(mul108(dr,s),mul108(r,ds)))
    g,v
end
const A108=(5,10)
const B108=(4,5)
const C108=(5,6)
const D108=(5,9)
const E108=(6,10)
const basis108=((A108,B108),(A108,C108),(D108,C108),(D108,E108))
function cert108(pair,x,y,other=nothing)
    i,j=pair
    I=data108(i...,x,y)
    J=data108(j...,x,y)
    @assert I.f[2]<0<J.f[1] && J.h[1]>I.h[2]
    for l=2:6,s=l+1:10
        k=(l,s)
        k in pair && continue
        g,v=gap108(I,J,data108(l,s,x,y))
        if !isnothing(other) && k in other
            @assert v[2]<0 || v[1]>0
        elseif g[1]<=0
            @assert y-x>1//10^7
            mid=(x+y)/2
            return cert108(pair,x,mid,other)+cert108(pair,mid,y,other)
        end
    end
    1
end
function root108(t,x,y)
    left=basis108[t]
    right=basis108[t+1]
    k=only(setdiff(right,left))
    gap(z)=first(gap108([data108(a...,z,z) for a in (left...,k)]...))
    @assert gap(x)[1]>0>gap(y)[2]
    for _=1:40
        mid=(x+y)/2
        g=gap(mid)
        if g[1]>0
            x=mid
        else
            @assert g[2]<0
            y=mid
        end
    end
    x,y
end
function run108()
    setprecision(BigFloat,256) do
        rows=NamedTuple[]
        t=1
        cells=0
        for z=0:399
            x=z//big(100)
            y=(z+1)//big(100)
            pair=basis108[t]
            if z in (44,47,92)
                right=basis108[t+1]
                cells+=cert108(pair,x,y,right)+cert108(right,x,y,pair)
                a,b=root108(t,x,y)
                case=(;t,z,lo=a,hi=b,cells,status="UNIQUE_ROOT")
                println(case)
                push!(rows,case)
                t+=1
            else
                cells+=cert108(pair,x,y)
            end
        end
        println(cells)
        write3("E108.csv",rows)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run108()
