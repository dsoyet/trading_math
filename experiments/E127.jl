include("phase3.jl")
include("read3.jl")
struct I127
    l::Float64
    u::Float64
    function I127(l,u)
        @assert isfinite(l) && isfinite(u) && l<=u
        new(l,u)
    end
end
I127(x::Integer)=(@assert abs(x)<2^52; I127(Float64(x),Float64(x)))
function I127(x::Rational)
    f=Float64(x)
    @assert prevfloat(f)<=x<=nextfloat(f)
    I127(prevfloat(f),nextfloat(f))
end
Base.zero(::Type{I127})=I127(0)
Base.:-(a::I127)=I127(-a.u,-a.l)
Base.:+(a::I127,b::I127)=I127(prevfloat(a.l+b.l),nextfloat(a.u+b.u))
Base.:-(a::I127,b::I127)=a+(-b)
function Base.:*(a::I127,b::I127)
    v=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u)
    I127(prevfloat(minimum(v)),nextfloat(maximum(v)))
end
function Base.:/(a::I127,b::I127)
    @assert b.l>0
    a*I127(prevfloat(1/b.u),nextfloat(1/b.l))
end
for op in (:+,:-,:*,:/)
    @eval Base.$op(a::I127,b::Integer)=Base.$op(a,I127(b))
    @eval Base.$op(a::Integer,b::I127)=Base.$op(I127(a),b)
end
Base.sqrt(a::I127)=(@assert a.l>=0; I127(max(0.,prevfloat(sqrt(a.l))),nextfloat(sqrt(a.u))))
Base.abs(a::I127)=I127(max(0.,a.l,-a.u),max(-a.l,a.u))
sq127(x)=x*x
const pi127=I127(prevfloat(Float64(pi)),nextfloat(Float64(pi)))
const a127=sqrt(2/pi127)
function margin127(t)
    I127(-abs(t).u,abs(t).u)
end
function asin127(t)
    x=ans=t
    for j=1:48
        x=x*t*t*(2j-1)^2/(2j*(2j+1))
        ans=ans+x
    end
    ans+margin127(abs(x)*sq127(t)/(1-sq127(t)))
end
function model127(k,h)
    e=big(1)//big(10)^(2h)
    rho=1-e
    Y(i,j)=(rho^abs(i-j-k)+rho^abs(i-j+k))/2
    A(i,j)=(Y(i-k,j)+Y(i+k,j))/2
    (;e,Y,A,k,h)
end
function law127(z,n)
    A=z.A
    S=[A(i,j) for i=1:n,j=1:n]
    H=inv(S)
    @assert H*S==I
    L=[A(0,i) for i=1:n]
    b=H*L
    v=A(0,0)-sum(L.*b)
    R=I127((A(0,n+1)-sum(reverse(L).*b))/v)
    (;n,H=I127.(H),b=I127.(b),sd=sqrt(I127(v)),R,sd2=sqrt(1-sq127(R)),
        F=2asin127(R)/pi127,scale=sqrt(I127(A(0,0)/det(S))))
end
# p,s = -1 if constant, else number of added interior variables.
function eval127(g,c,m,p,s,x)
    n=g.n
    l=x[1]
    r=x[2]
    y=Vector{I127}(undef,n)
    u=l
    ix=2
    a=max(p,0)
    for i=1:m
        v=i==m ? -r : x[ix+=1]
        y[a+i]=(v-u)*c
        u=v
    end
    function end127(t,w,start,step)
        for i=1:t
            ix+=1
            v=x[ix]
            y[start+step*i]=(w-v)*c
            w=v
        end
        t<0 ? I127(0) : (x[ix+=1]-w)*c
    end
    f=end127(p,l,a+1,-1)
    h=end127(s,r,a+m,1)
    @assert ix==length(x)
    J=I127(0)
    for i=1:n
        d=I127(0)
        for j=1:n
            d=d+g.H[i,j]*y[j]
        end
        J=J+d*y[i]
        f=f+g.b[i]*y[i]
        h=h+g.b[n+1-i]*y[i]
    end
    A=f/g.sd
    B=h/g.sd
    if p<0 && s<0
        return J,J,I127(0),I127(0),I127(0),I127(0)
    elseif p<0 || s<0
        u=p<0 ? B : A
        return J+u*u,J,u,I127(0),I127(0),I127(0)
    end
    D=(B-g.R*A)/g.sd2
    E=(A-g.R*B)/g.sd2
    J+A*A+D*D,J,A,B,D,E
end
const rule127=[(sign*sqrt((3+b*2sqrt(I127(6)/5))/7),(18-b*sqrt(I127(30)))/72) for b in (-1,1) for sign in (-1,1)]
const coin127=[(I127(b),I127(1)/2) for b in (-1,1)]
function poly127(J,A,B,D,E,t,F)
    h=1-J/2+J*J/8-J*J*J/48
    t==0 && return h
    if t==1
        u=A*A
        return a127*A*(h-u/6*(1-J/2+J*J/8)+u*u/40*(1-J/2)-u*u*u/336)
    end
    function w(a,d)
        u=a*a
        v=d*d
        a*d*((1-J/2+J*J/8)/2-(1-J/2)*(u+v/3)/8+(u*u+2u*v/3+v*v/5)/48)
    end
    F*h+sq127(a127)*(w(A,D)+w(B,E))
end
function part127(g,c,m,p,s,high)
    n=g.n
    t=(p>=0)+(s>=0)
    d=n+1+t
    calc(x)=eval127(g,c,m,p,s,x)
    if n>high
        tr=mx=linear=I127(0)
        for j=1:d
            x=fill(I127(0),d)
            x[j]=I127(1)
            Q,J,A=calc(x)
            tr=tr+(3<=j<=n+1 ? Q/3 : Q)
            mx=mx+sqrt(abs(Q))
            if t==1 && j==(p>=0 ? 1 : 2)
                linear=a127*A
            end
        end
        t==0 && return 1+margin127(tr/2)
        t==1 && return linear+margin127(a127*mx*tr/2)
        return margin127((abs(g.F)+sq127(a127))*tr/2)
    end
    M=0.
    for x in Iterators.product(fill((I127(-1),I127(1)),d)...)
        M=max(M,calc(x)[1].u)
    end
    rules=[3<=i<=n+1 ? rule127 : coin127 for i=1:d]
    moment=z=I127(0)
    for w in Iterators.product(rules...)
        x=first.(w)
        wt=prod(last.(w))
        Q,J,A,B,D,E=calc(x)
        factor=(p>=0 ? x[1] : I127(1))*(s>=0 ? x[2] : I127(1))
        moment=moment+wt*Q*Q*Q
        z=z+factor*wt*poly127(J,A,B,D,E,t,g.F)
    end
    U=I127(M,M)
    k=t==0 ? I127(1)/384 : t==1 ? a127*sqrt(U)/384 : abs(g.F)/384+sq127(a127)/96
    z+margin127(k*U*moment)
end
function bounds127(z,r,js,N,high)
    (;k,h,e,A,Y)=z
    d=r*k^2//200
    c=I127(d//big(10)^(3h))/a127
    q=c*a127/sqrt(I127((2*e-e^2)/4))
    @assert q.u<1
    g=[law127(z,n) for n=1:N+1]
    scale=[g[1].scale]
    pow=I127(1)
    for n=2:N+1
        pow=pow*c*a127
        push!(scale,pow*g[n].scale)
    end
    P=I127[]
    for m=1:N
        t=I127(0)
        for p=-1:N-m,s=p:N-m-max(p,0)
            n=m+max(p,0)+max(s,0)
            t=t+(p==s ? 1 : 2)*scale[n]*part127(g[n],c,m,p,s,high)
        end
        t=t+margin127((N-m+4)*scale[N+1])
        push!(P,I127(max(0.,t.l),t.u))
    end
    map(js) do j
        C(i)=Y(j,i)-A(0,i)
        L=I127(maximum(abs(C(i)) for i=-2k:2k))
        W(m)=I127(sum((m-abs(i))*C(i) for i=1-m:m-1))
        U=1/(1-q)
        tail=4scale[N+1]*(abs(W(N+1))*U+L*q*U*U*(2(N+1)+(1+q)*U))
        res=(sum(W(m)*P[m] for m=1:N)+margin127(tail))/I127(e^2)
        (;k,h,r,j,N,high,lo=res.l,hi=res.u,state=res.l>=0 ? "nonnegative" : res.u<0 ? "negative" : "open")
    end
end
function run127(;N=8,high=4,file="E127.csv",source="E071.csv")
    rows=NamedTuple[]
    for ((k,h,r),a) in groups3(t->(t.k,t.h,t.r),filter(t->t.state=="open",rows3(source)))
        now()<limit3 || return
        b=bounds127(model127(k,h),r,[t.j for t in a],N,high)
        for (w,t) in zip(b,a)
            @assert t.lo<=w.hi && w.lo<=t.hi
        end
        append!(rows,b)
        !isdefined(@__MODULE__,:CHECK3) && println(first(b))
    end
    write3(file,rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run127()
