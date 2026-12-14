include("phase3.jl")
include("read3.jl")
function rule72(rho,gamma)
    H=1/sqrt(pi)
    tau=sqrt(1/3-1/(pi*sqrt(3)))
    z=1.64485362695147
    lam=(1+rho,1-rho)
    bound=z*H/(gamma*tau)
    if bound>=sqrt(sum(v>0 ? 1/v : 0. for v in lam)/2)
        a=map(v->Float64(v==0),lam)
    else
        low,high=0.,1e8
        for t=1:100
            u=(low+high)/2
            if u*sqrt(sum(v/(1+u*v)^2 for v in lam)/2)<bound
                low=u
            else
                high=u
            end
        end
        a=map(v->1/(1+low*v),lam)
    end
    meanloss=tau^2/(4H)*sum(x->(1-x)^2,a)
    risk=z*tau/gamma*sqrt(sum(lam[j]*a[j]^2 for j=1:2)/2)
    (;a,meanloss,risk)
end
function adjust72(Y,D,Z,goal,idx)
    q=sign.(Y)
    gap=goal-Z
    for j in idx
        direction=-q[j]*D[j]
        direction*gap>0 || continue
        f=min(2.,gap/direction)
        q[j]*=1-f
        gap-=f*direction
        abs(gap)<1e-12 && break
    end
    @assert abs(dot(q,D)-goal)<1e-7 && maximum(abs,q)<=1
    loss=sum(abs,Y)-dot(q,Y)
    @assert loss>=-1e-7
    max(0.,loss)
end
function pair72(i,x,N,b,rho)
    gamma=sqrt(N/b)
    (;a,meanloss,risk)=rule72(rho,gamma)
    n=N*b
    Y=(x[1:n]+x[3:n+2])/2
    D=(x[1:n]-x[3:n+2])/2
    rng=Xoshiro(4620000+i)
    loss=zeroed=variance=initial=0.
    noise=zeros(128)
    fallback=0
    function target(z,w,f)
        s=f[1]*(z+w)/2
        t=f[2]*(z-w)/2
        s+t,s-t
    end
    varpair(u,v)=((1+rho)*(u+v)^2+(1-rho)*(u-v)^2)/2
    for j=1:2:N
        yy=ntuple(h->view(Y,(j+h-2)*b+1:(j+h-1)*b),2)
        dd=ntuple(h->view(D,(j+h-2)*b+1:(j+h-1)*b),2)
        Z=ntuple(h->dot(sign.(yy[h]),dd[h]),2)
        R=target(Z...,a)
        G=target(Z...,(Float64(rho== -1),Float64(rho==1)))
        feasible(y)=all(abs(y[h])<=sum(abs,dd[h]) for h=1:2)
        if !feasible(R)
            R=(0.,0.)
            fallback+=1
        end
        feasible(G) || (G=(0.,0.))
        initial+=varpair(Z...)
        variance+=varpair(R...)
        for h=1:2
            idx=sortperm(abs.(yy[h]./dd[h]))
            loss+=adjust72(yy[h],dd[h],Z[h],R[h],idx)
            zeroed+=adjust72(yy[h],dd[h],Z[h],G[h],idx)
        end
        for k=1:128
            u=rand(rng,Bool) ? 1 : -1
            v=rand(rng)<(1+rho)/2 ? u : -u
            noise[k]+=u*R[1]+v*R[2]
        end
    end
    hits=count(t->loss-t<=(meanloss+risk)*N,noise)
    cover=risk==0 ? -1 : count(t->t>=-risk*N,noise)
    (;i,N,b,rho,gamma,plus=a[1],minus=a[2],meanloss,risk,actual=loss/N,zeroed=zeroed/N,variance=variance/n,initial=initial/n,hits,cover,fallback)
end
function run72()
    rows=NamedTuple[]
    for i=1:128
        now()<limit3 || return
        x=randn(Xoshiro(4610000+i),65538)
        for N in (64,256),b in (N,N÷4,N÷16),rho in (0.,.8,-.8,1.,-1.)
            push!(rows,pair72(i,x,N,b,rho))
        end
    end
    write3("E072.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run72()
