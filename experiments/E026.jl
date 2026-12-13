include("human_common.jl")
# Internal variation only, with no entry or exit charge. Full signs suffice
# for the scalarized objective by a shared threshold uniform on [-1,1].
function two(g,c)
    a=b=0.
    n=length(g)
    back=Matrix{Int8}(undef,2,n)
    for t=1:n
        back[1,t]=a>=b-2c ? 1 : 2
        back[2,t]=b>=a-2c ? 2 : 1
        a,b=max(a,b-2c)-g[t],max(b,a-2c)+g[t]
    end
    j=a>=b ? 1 : 2
    q=zeros(n)
    for t=n:-1:1
        q[t]=j==1 ? -1 : 1
        j=back[j,t]
    end
    (;q,v=max(a,b))
end
function envelope(x,f,internal)
    U(q)=internal ? sum(abs,diff(q)) : turn(q)
    function point(q)
        (;q,y=dot(q,x),u=U(q))
    end
    a=point(ifelse.(x.>=0,1.,-1.))
    b=point(internal ? fill(sum(x)>=0 ? 1. : -1.,length(x)) : zeros(length(x)))
    b.y>=f && return (;lo=0.,hi=0.,witness=b.q,mix=b.q,steps=0)
    for steps=1:100
        @assert a.y>=f>b.y && a.u>b.u
        c=(a.y-b.y)/(a.u-b.u)
        p=internal ? two(x,c) : pathdp(x,c)
        z=point(p.q)
        @assert abs(z.y-c*z.u-p.v)<1e-7
        lb=(f-p.v)/c
        weight=clamp((f-b.y+1e-9)/(a.y-b.y),0,1)
        ub=weight*a.u+(1-weight)*b.u
        if ub-lb<1e-5
            mix=weight.*a.q.+(1-weight).*b.q
            @assert dot(x,mix)>=f-1e-8 && U(mix)+1e-6>=lb
            return (;lo=lb,hi=U(mix),witness=a.q,mix,steps)
        end
        if z.y>=f
            a=z
        else
            b=z
        end
    end
    error("envelope did not close")
end
function range_tv(x,f)
    n=length(x)
    flip=[isodd(t) ? -1 : 1 for t=1:n]
    minbound=envelope(x,f,false)
    opposite=envelope(x.*flip,f,true)
    q=opposite.witness.*flip
    feasible=turn(q)
    top=2n-opposite.lo
    # For full signs U + alternating internal TV = 2n. For any q, at most 2n.
    @assert dot(x,q)>=f-1e-8 && all(abs.(q).<=1)
    @assert feasible<=top+1e-6
    (;minlo=minbound.lo,minhi=minbound.hi,maxwitness=feasible,maxlo=max(feasible,2n-opposite.hi-4),
        maxhi=top,minsteps=minbound.steps,maxsteps=opposite.steps,shortfall=max(0,f-dot(q,x),f-dot(minbound.mix,x)))
end
function test_tv()
    rng=Xoshiro(262626)
    for n=2:7, rep=1:8
        x=randn(rng,n)
        f=.82sum(abs,x)
        a=range_tv(x,f)
        b=costlp(x,0,0.;floorval=f,mode=:mintv)
        @assert abs(a.minhi+b.lo)<1e-5
        best=0.
        for v in Iterators.product(ntuple(_->(-1.,1.),n)...)
            q=collect(v)
            dot(q,x)>=f && (best=max(best,turn(q)))
            for i=1:n
                p=copy(q)
                p[i]=(f-dot(q,x))/x[i]+q[i]
                abs(p[i])<=1 && (best=max(best,turn(p)))
            end
        end
        @assert a.maxlo-1e-6<=best<=a.maxhi+1e-6
    end
end
function batch(g)
    test_tv()
    file=joinpath(dest,"E026-$g.csv")
    rows=isfile(file) ? readlines(file) : ["id,rho,alpha,status,minlo,minhi,maxwitness,maxlo,maxhi,minsteps,maxsteps,shortfall,seconds"]
    meta=readlines(joinpath(data,"index.csv"))
    for i=1:100
        now()<deadline || return
        id="D00$g-"*lpad(i,3,'0')
        x=window(sample(id),10000,0)
        rho=split(meta[100*(g-1)+1+i],',')[3]
        for alpha in (.999,.99,.95,.90)
            key="$id,$rho,$alpha,"
            any(startswith(key),rows) && continue
            z=@timed range_tv(x,alpha*sum(abs,x))
            push!(rows,key*join(("CERTIFIED_RANGE",values(z.value)...,z.time),','))
            savepoint(file,rows)
        end
    end
end
batch(parse(Int,only(ARGS)))
