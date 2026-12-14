include("phase3.jl")
include("read3.jl")
const Z134=10^15
const PL134=big(333)//106
const PU134=big(355)//113
function rad134(x,hi=false)
    @assert x>=0
    y=isqrt(fld(big(numerator(x))*10^18,denominator(x)))
    @assert y^2<=x*big(10)^18<(y+1)^2
    (y+hi)//big(10)^9
end
function arcs134(x,hi=false)
    y=t=x
    for i=1:10
        t=t*x^2*(2i-1)^2//(2i*(2i+1))
        y+=t
    end
    hi && (y+=t*x^2/(1-x^2))
    y
end
function time134(m)
    t=1//(2m)
    a=PL134/(2arcs134(rad134(t,true),true))
    b=PU134/(2arcs134(rad134(t)))
    floor(BigInt,a*10^8)//10^8,ceil(BigInt,b*10^8)//10^8
end
function exp134(x,hi=false)
    N=2^18
    @assert 0<=x<=128
    t=hi ? N/(N+x) : (N-x)/N
    a=hi ? ceil(Int,t*Z134) : floor(Int,t*Z134)
    for _=1:18
        a=Int((Int128(a)*a+(hi ? Z134-1 : 0))÷Z134)
    end
    a//big(Z134)
end
function moment134()
    g=96
    n=8g
    k=[floor(Int,Z134*exp134(big(i)^2//(4g^2))/(g*rad134(4PU134,true))) for i=1:2n]
    u=[sum(k[i+j] for i=1:n) for j=1:n]
    v=[sum(Int128(i-1)*k[i+j] for i=1:n)÷g for j=1:n]
    a=Rational{BigInt}[]
    for l=1:4
        push!(a,2sum(u[i]*v[i] for i=1:n)//(big(Z134)^2*g))
        u=[Int(sum(Int128(k[abs(i-j)+1])*u[i] for i=1:n)÷Z134) for j=1:n]
    end
    a
end
function prob134(hi)
    g=64
    n=16g
    p=Int[]
    for i=0:n-1
        j=i-8g
        r=hi ? min(abs(j),abs(j+1)) : max(abs(j),abs(j+1))
        x=Z134*exp134(big(r)^2//(2g^2),hi)/(g*rad134(2*(hi ? PL134 : PU134),!hi))
        push!(p,hi ? ceil(Int,x) : floor(Int,x))
    end
    @assert sum(p)<2Z134
    roundout(a)=Int((a+(hi ? Z134-1 : 0))÷Z134)
    A=fill(Z134,n,n)
    B=similar(A)
    function step!(positive)
        for j=1:n
            z=Int128(0)
            k=positive ? n : 1
            for i in (positive ? (1:n) : (n:-1:1))
                # A[j,k] already integrates everything to the right of k.
                while 1<=k<=n
                    low=i+j+k-3-24g
                    ok=positive ? (hi ? low+3>0 : low>=0) : (hi ? low<0 : low+3<=0)
                    ok || break
                    z+=Int128(p[k])*A[j,k]
                    k+=positive ? -1 : 1
                end
                B[i,j]=roundout(z)
            end
        end
        @assert 0<=minimum(B)<=maximum(B)<2Z134
    end
    step!(false)
    A,B=B,A
    probs=Rational{BigInt}[]
    for l=1:(hi ? 3 : 36)
        step!(true)
        A,B=B,A
        if l%3==0
            step!(false)
            t=Int128(0)
            for j=1:n
                t+=Int128(p[j])*roundout(sum(Int128(p[i])*B[i,j] for i=1:n))
            end
            a=2roundout(t)//big(Z134)
            # exp(32)>10^13 by the partial sum of its series.
            @assert sum(big(32)^j//factorial(big(j)) for j=0:50)>big(10)^13
            push!(probs,hi ? a+(l+4)//big(10)^12 : a)
        end
    end
    probs
end
function bound134(m,M,up,down)
    k=m÷2
    L,T=time134(m)
    a=b=big(0)//1
    for l=1:m-1
        d=2m-l-1
        u=2*(1/rad134(l)-1/rad134(l+1,true))/(PL134*rad134(d))
        v=2*(1/rad134(l,true)-1/rad134(l+1))/(PU134*rad134(d,true))
        if l<=k && l<T
            @assert l<L
            if m<=9
                x=big(l)//(d*(d-2l))
                a+=(L-l)*2rad134(x)*M[l]*exp134(10*(1//(4d)+x/6))/rad134(2d*PU134^2,true)
            end
        elseif l<=k
            b+=(l-L)*u*4rad134(l,true)/rad134(2PL134^2*d*(d-2l))
        elseif l<T
            b+=(T-l)*u/2
        elseif l>k+1
            R=big(4)*(l-k-1)*k*d//((l-1)*(m-l)*(m-1))
            x=rad134(R/(1+R))
            a+=(l-T)*v*(1-2//d)*(x+x^3/6+3x^5/40)/PU134
        end
    end
    if m==3
        b+=(T-3)*only(up)/2
        a+=sum((3j-T)*down[j]/2 for j=2:length(down))
    end
    pos=floor(Int,a*Z134)
    neg=ceil(Int,b*Z134)
    (;m,pos,neg,lower=pos-neg,upper=Z134,unit=Z134,status=pos>neg ? "POSITIVE" : "OPEN")
end
function run134()
    M=moment134()
    up=prob134(true)
    down=prob134(false)
    a=[bound134(m,M,up,down) for m=3:2:127]
    write3("E134.csv",a)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run134()
