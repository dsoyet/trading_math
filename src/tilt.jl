# log M, mean, variance under exponential tilting of a single position.
function cumul3(u,grid)
    x=abs(u)
    if grid
        y=exp(-x)
        z=1+y+y*y
        return x+log(z/3),sign(u)*(1-y*y)/z,(y+4y*y+y^3)/z^2
    end
    if x<.002
        z=x*x
        return z*(1/6+z*(-1/180+z/2835)),u*(1/3+z*(-1/45+2z/945)),1/3+z*(-1/15+2z/189)
    end
    y=exp(-2x)
    d=-expm1(-2x)
    x+log(d/(2x)),sign(u)*((1+y)/d-1/x),1/x^2-4y/d^2
end
logmg3(y,grid)=sum(u->first(cumul3(u,grid)),y)
function tilt3(A,f,grid)
    m=size(A,2)
    w=zeros(m)
    for rep in 1:60
        y=A*w
        v=cumul3.(y,grid)
        obj=sum(first,v)-f*sum(w)
        g=A'*getindex.(v,2).-f
        J=findall((w.>0).|(g.<0))
        norm(min.(w,g),Inf)<1e-8 && break
        H=A'*(getindex.(v,3).*A)+1e-10I
        d=zeros(m)
        d[J]=H[J,J]\g[J]
        if dot(g,w-max.(0.,w-d))<=0
            d=g/opnorm(H,Inf)
        end
        moved=false
        for k=0:32
            z=max.(0.,w-d*2.0^(-k))
            dv=dot(g,z-w)
            if dv<0 && logmg3(A*z,grid)-f*sum(z)<obj+1e-4dv
                w=z
                moved=true
                break
            end
        end
        moved || break
    end
    w
end
function prob3(A,lo,hi,base,grid,n)
    @assert 0<lo<=hi
    if base.upper<lo-1e-7
        return (;rateLo=Inf,rateHi=Inf,method="EMPTY",w=zeros(3),v=zeros(3))
    end
    w=tilt3(A,lo,grid)
    small=max(0.,(lo*sum(w)-logmg3(A*w,grid))/n)
    big=Inf
    method="OPEN"
    best=zeros(3)
    if !grid && base.lower>hi
        radius=(base.lower-hi)/(base.lower+maximum(sum(abs,A;dims=1)))
        big=-size(A,1)*log(radius)/n
        method="CUBE"
    end
    for frac in (0.,.10,.25,.45,.7,.9)
        v=tilt3(A,hi+frac*max(0.,base.lower-hi),grid)
        y=A*v
        if grid && minimum(A'*sign.(y))>=hi+1e-8 && size(A,1)*log(3)/n<big
            big=size(A,1)*log(3)/n
            method="POINT"
            best=v
        end
        L=logmg3(y,grid)
        b=0.
        for j=1:size(A,2)
            # Any nonnegative eta yields a bound. Minimize by doubling and bisection.
            col=view(A,:,j)
            slope(t)=sum(col[i]*cumul3(y[i]-t*col[i],grid)[2] for i=eachindex(y))-hi
            l,r=0.,1.
            while slope(r)>0 && r<1024
                r*=2
            end
            for _=1:15
                mid=(l+r)/2
                if slope(mid)>0
                    l=mid
                else
                    r=mid
                end
            end
            b+=exp(min(0.,l*hi+logmg3(y-l*col,grid)-L))
            b>=1 && break
        end
        b<1-1e-8 || continue
        a=(1-b)/2
        t=minimum((logmg3((1+z)*y,grid)-L-log(a))/z for z in (0.01,.025,.05,.1,.2,.4,.8,1.6))
        if (t-L-log(a))/n<big
            big=(t-L-log(a))/n
            best=v
            method="TILT"
        end
    end
    @assert small<=big+1e-7
    (;rateLo=small,rateHi=big,method,w,v=best)
end
