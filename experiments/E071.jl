include("E054.jl")
function refine71(k,h,r,j)
    t=big(1)//big(10)^h
    e=t^2
    rho=1-e
    d=r*k^2//200
    c=13d*t^3/10
    X(i,l)=rho^abs(i-l)
    Y(i,l)=(X(i,l-k)+X(i,l+k))/2
    A(i,l)=(Y(i-k,l)+Y(i+k,l))/2
    v=A(0,0)
    B=Y(j,0)-v
    beta=B/v
    alpha=A(0,1)/v
    D=:res
    function cov(a,b)
        if a===D
            return b===D ? 1+v-2Y(j,0) : Y(j,b)-A(0,b)
        end
        b===D ? Y(j,a)-A(0,a) : A(a,b)
    end
    R(a,b)=cov(a,b)-cov(a,0)*cov(b,0)/v
    s,S=sqrt54(R(1,1))
    z=sqrt54(R(D,D))[2]
    @assert s>0 && 0<alpha<1
    lo=hi=B
    err=4c^2*abs(beta)+8c^3*z/v
    for i in (-1,1)
        a=d*t^3*R(D,i)
        l,u=minmax(a/s,a/S)
        lo+=l
        hi+=u
        conditional(a,b)=R(a,b)-R(a,i)*R(b,i)/R(i,i)
        function m(a)
            b=R(a,i)/R(i,i)
            2c*(abs(b)+abs(cov(a,0)/v-alpha*b))
        end
        Z=sqrt54(conditional(D,D))[2]
        density=2c^2*(1/v+(1+alpha)^2/s^2)
        bad=zero(v)
        for (b,f) in ((-i,-alpha),(2i,one(v)))
            y,Ymax=sqrt54(conditional(b,b))
            @assert y>0
            a=d^2*e^3*f*conditional(D,b)
            l,u=minmax(a/(s*y),a/(S*Ymax))
            lo+=l
            hi+=u
            bad+=min(1,(2c+m(b))/y)
        end
        err+=8c^2/s*(2m(D)+2density*Z+4Z*bad)
    end
    l,u=(lo-err)/e^2,(hi+err)/e^2
    @assert l isa Rational{BigInt} && u isa Rational{BigInt} && l<=u
    (;k,h,r,j,lo=Float64(l),hi=Float64(u),state=l>=0 ? "nonnegative" : u<0 ? "negative" : "open")
end
function run71()
    now()<limit3 || return
    base=rows3("E054.csv")
    rows=[refine71(t.k,t.h,t.r,t.j) for t in base if t.state=="open"]
    for w in rows
        t=only(filter(z->(z.k,z.h,z.r,z.j)==(w.k,w.h,w.r,w.j),base))
        @assert t.lo<=w.hi && w.lo<=t.hi
    end
    write3("E071.csv",rows)
    for (key,g) in groups3(t->(t.k,t.h,t.r),base)
        st=[t.state=="open" ? only(z.state for z in rows if (z.k,z.h,z.r,z.j)==(t.k,t.h,t.r,t.j)) : t.state for t in g]
        if any(t->t.state=="open",g) && !any(t->t.state=="negative",g)
            println(key," ", "negative" in st ? "-" : "open" in st ? "?" : "+")
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run71()
