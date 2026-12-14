include("E127.jl")
function exit128(g,c,m,p,x)
    n=g.n
    l,r=x[1],x[2]
    k=2
    u=I127[]
    for j=0:n
        v=j==p ? l : j==p+m ? -r : x[k+=1]
        push!(u,v*c)
    end
    @assert k==n+1
    y=diff(u)
    a=(-first(u)-c*l+sum(g.b.*y))/g.sd
    b=(last(u)-c*r+sum(g.b.*reverse(y)))/g.sd
    d=(b-g.R*a)/g.sd2
    e=(a-g.R*b)/g.sd2
    J=sum(y[i]*g.H[i,j]*y[j] for i=1:n for j=1:n)
    J+a*a+d*d,J,a,b,d,e
end
function part128(g,c,m,p,high)
    n=g.n
    calc(x)=exit128(g,c,m,p,x)
    if n>high
        tr=mx=z=I127(0)
        for j=1:n+1
            x=fill(I127(0),n+1)
            x[j]=I127(1)
            Q,J,a,b=calc(x)
            tr=tr+(j>2 ? Q/3 : Q)
            mx=mx+sqrt(abs(Q))
            j<=2 && (z=z+(j==1 ? a : b))
        end
        return 1+a127*z+margin127((1+abs(g.F)+2a127*mx+sq127(a127))*tr/2)
    end
    M=maximum(calc(x)[1].u for x in Iterators.product(fill((I127(-1),I127(1)),n+1)...))
    U=I127(M,M)
    z=moment=I127(0)
    for w in Iterators.product(coin127,coin127,fill(rule127,n-1)...)
        x=first.(w)
        l,r=x[1],x[2]
        wt=prod(last.(w))
        Q,J,a,b,d,e=calc(x)
        moment=moment+wt*Q*Q*Q
        f(t,A)=poly127(J,A,b,d,e,t,g.F)
        z=z+wt*(f(0,a)+l*f(1,a)+r*f(1,b)+l*r*f(2,a))
    end
    z+margin127(((1+abs(g.F)+2a127*sqrt(U))/384+sq127(a127)/96)*U*moment)
end
function exitbounds128(z,r,js,N,high)
    (;k,h,e,A,Y)=z
    c=I127((r*k^2//200)//big(10)^(3h))/a127
    q=c*a127/sqrt(I127((2*e-e^2)/4))
    @assert q.u<1
    g=[law127(z,n) for n=1:N+1]
    B(n)=g[n].scale*foldl(*,fill(c*a127,n-1);init=I127(1))
    P=I127[]
    for m=1:N
        v=sum(B(n)*sum(part128(g[n],c,m,p,high) for p=0:n-m) for n=m:N)
        push!(P,I127(max(0.,v.l),(v+4(N-m+2)*B(N+1)).u))
    end
    map(js) do j
        C(i)=Y(j,i)-A(0,i)
        W(m)=I127(sum(C(a-b) for a=1:m,b=1:m))
        L=I127(maximum(abs(C(i)) for i=-2k:2k))
        t=1/(1-q)
        rem=4B(N+1)*L*t*((N+1)^2+2(N+1)*q*t+q*(1+q)*t*t)
        v=(sum(P[m]*W(m) for m=1:N)+margin127(rem))/I127(e^2)
        (;k,h,r,j,N,high,lo=v.l,hi=v.u,state=v.l>0 ? "positive" : v.u<0 ? "negative" : "open")
    end
end
function run128()
    rows=NamedTuple[]
    for ((k,h,r),a) in groups3(t->(t.k,t.h,t.r),rows3("E127.csv"))
        now()<limit3 || return
        b=exitbounds128(model127(k,h),r,[t.j for t in a],8,4)
        for (w,t) in zip(b,a)
            @assert t.lo<=w.hi && w.lo<=t.hi
        end
        append!(rows,b)
        !isdefined(@__MODULE__,:CHECK3) && println(first(b))
    end
    write3("E128.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run128()
