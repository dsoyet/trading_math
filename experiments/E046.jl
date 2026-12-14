include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/tilt.jl")
function groupopt(A)
    n,m=size(A)
    model=labmodel()
    @variable(model,-1<=q[1:n]<=1)
    @variable(model,z)
    c=@constraint(model,[j=1:m],sum(q[i]*A[i,j] for i=1:n)>=z)
    @objective(model,Max,z)
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    x=clamp.(value.(q),-1.,1.)
    w=max.(dual.(c),0.)
    w./=sum(w)
    lower=minimum(A'*x)
    upper=sum(abs,A*w)
    err=max(abs(upper-lower),abs(objective_value(model)-lower))
    @assert err<1e-6
    (;lower,upper,err,q=x,w,status=termination_status(model),seconds=solve_time(model))
end
function rate46(g)
    BLAS.set_num_threads(1)
    p=joinpath(phase3,"E046-$g.csv")
    for r in rows3("E045-$g.csv")
        r.alpha==.9 || continue
        i,rho,n=r.i,r.rho,r.n
        x=d023(i,rho,n)
        @assert hash3(x)==r.hash
        for h=1:2
            now()<limit3 || return
            seen3(p,join((i,rho,n,h,"grid"),',')) && continue
            A=[sum(x[(t-1)*h+j:t*h+j-1]) for t=1:div(n,h),j=1:3]
            o=groupopt(A)
            h==1 && @assert abs(o.lower-r.Vlo)<1e-6
            q=repeat(o.q;inner=h)
            @assert abs(minimum(spectrum(x,q))-o.lower)<1e-7
            lo,hi=minmax(r.Vlo,r.Vhi)
            file="E046-$(i)_$(rho)_$(n)_$h.bin"
            atomic(io->write(io,o.q,o.w),joinpath(phase3,file))
            for (law,grid) in (("box",false),("grid",true))
                seen3(p,join((i,rho,n,h,law),',')) && continue
                run=@timed prob3(A,.9lo,.9hi,o,grid,n)
                z=run.value
                checkpoint3(p,(;i,rho,n,h,law,alpha=.9,seed=r.seed,hash=r.hash,
                    lo=o.lower,hi=o.upper,err=o.err,status=o.status,sec=o.seconds,
                    retentionLo=o.lower/hi,retentionHi=o.upper/lo,rateLo=z.rateLo,rateHi=z.rateHi,
                    method=z.method,tiltsec=run.time,w1=z.w[1],w2=z.w[2],w3=z.w[3],
                    v1=z.v[1],v2=z.v[2],v3=z.v[3],file))
            end
        end
    end
end
function sample46()
    n=384
    p=joinpath(phase3,"E046-profit.csv")
    for g=1:32
        now()<limit3 || return
        seen3(p,string(g)) && continue
        pos=zeros(Int,4)
        neg=zeros(Int,4)
        both=zeros(Int,4)
        for i=(g-1)*1024+1:g*1024
            rng=Xoshiro(2410000+i)
            x=randn(rng,n+2)
            for j=2:length(x)
                x[j]=.6*x[j-1]+.8*x[j]
            end
            y=copy(x)
            y[2:2:end].*=-1
            for h=1:2, grid in (false,true)
                q=repeat(grid ? rand(rng,-1:1,div(n,h)) : 2rand(rng,div(n,h)).-1;inner=h)
                j=2h-1+grid
                a=minimum(spectrum(x,q))>0
                b=minimum(spectrum(y,q))>0
                pos[j]+=a
                neg[j]+=b
                both[j]+=a&&b
            end
        end
        checkpoint3(p,(;g,n,count=1024,p1=pos[1],p2=pos[2],p3=pos[3],p4=pos[4],
                        m1=neg[1],m2=neg[2],m3=neg[3],m4=neg[4],
                        b1=both[1],b2=both[2],b3=both[3],b4=both[4]))
    end
end
g=parse(Int,only(ARGS))
@assert 0<=g<=4
g==0 ? sample46() : rate46(g)
