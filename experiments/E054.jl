include("phase3.jl")
include("read3.jl")
function sqrt54(x)
    scale=big(10)^30
    l=isqrt(fld(numerator(x)*scale^2,denominator(x)))
    l//scale,(l+1)//scale
end
function bound54(k,h,r,j)
    t=big(1)//big(10)^h
    eps=t^2
    rho=1-eps
    d=r*k^2//200
    c=13d*t^3/10
    @assert c isa Rational
    X(i,l)=rho^abs(i-l)
    Y(i,l)=(X(i,l-k)+X(i,l+k))/2
    cov(i,l)=(Y(i-k,l)+Y(i+k,l))/2
    v=cov(0,0)
    B=Y(j,0)-v
    beta=B/v
    z2=1+v-2Y(j,0)-B*beta
    s2=v-cov(0,1)^2/v
    z=sqrt54(z2)[2]
    s,S=sqrt54(s2)
    @assert s>0 && 0<=z2<=z*z && s*s<=s2<=S*S
    a=d*t^3*sum(Y(j,i)-cov(0,i)-beta*cov(0,i) for i in (-1,1))
    ml,mh=minmax(a/s,a/S)
    R=2c^2*max(abs(ml),abs(mh))/v+8c^2*abs(beta)+32c^2*(z/s)*(1+4c/s)
    lo,hi=(B+ml-R)/eps^2,(B+mh+R)/eps^2
    @assert lo isa Rational{BigInt} && hi isa Rational{BigInt}
    (;k,h,r,j,limit=Float64(d-(k*k-j*j)//2),lo=Float64(lo),hi=Float64(hi),state=lo>=0 ? "nonnegative" : hi<0 ? "negative" : "open")
end
function rows54()
    [bound54(k,h,r,j) for k in (1,2,4) for h in (1,2,3,4,6) for r in (80,99,100,101,120) for j=0:k-1]
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("E054.csv",rows54())
