include("human_common.jl")
include("../src/ddcert.jl")
function inner44(x,prev,J,H;ipm=false)
    n=length(prev)
    side=map(p->abs(p)<1e-8 ? 0 : Int(sign(p)),prev)
    # Reset just before a same-direction increase below the run high.
    prices=[0.;cumsum(x[2:end-1])]
    top=-Inf
    for t=1:n-1
        s=side[t]
        (t==1 || side[t-1]!=s) && (top=-Inf)
        top=max(top,s*prices[t])
        if s!=0 && side[t+1]==s && abs(prev[t+1])>abs(prev[t])+1e-7 && s*prices[t+1]<top+1e-9
            side[t]=0
        end
    end
    m=labmodel()
    if ipm
        set_attribute(m,"solver","ipm")
        set_attribute(m,"presolve","off")
    end
    @variable(m,0<=size[1:n]<=1)
    @variable(m,z)
    q=side.*size
    p=[0.;cumsum(x[2:end-1])]
    stop=falses(n)
    high=-Inf
    for t=1:n
        s=side[t]
        if s==0
            fix(size[t],0.;force=true)
            continue
        end
        if t==1 || side[t-1]!=s
            high=s*p[t]
        elseif s*p[t]<high+1e-9
            @constraint(m,size[t]<=size[t-1])
            stop[t]=true
        else
            high=s*p[t]
        end
    end
    for j=-1:1
        @constraint(m,z<=sum(x[t+1+j]*q[t] for t=1:n))
        if j in J
            e=@variable(m,[1:n])
            peak=@variable(m,[1:n],lower_bound=0.)
            for t=1:n
                old=t==1 ? 0. : e[t-1]
                @constraint(m,e[t]==old+x[t+1+j]*q[t])
                @constraint(m,peak[t]>=e[t])
                @constraint(m,e[t]>=peak[t]-H)
                t>1 && @constraint(m,peak[t]>=peak[t-1])
            end
        end
    end
    @objective(m,Max,z)
    optimize!(m)
    assert_is_solved_and_feasible(m)
    v=clamp.(value.(size),0.,1.)
    for t=2:n
        stop[t] && (v[t]=min(v[t],v[t-1]))
    end
    y=side.*v
    raw=absdraw(x,1,y,J,0.)
    y.*=min(1.,H/max(raw,eps()))
    violation=max(0.,absdraw(x,1,y,J,0.)-H)
    # Every point with a same-side increase must dominate every earlier price within the realized run.
    start=1
    adds=0
    for t=2:n
        if y[t]*y[t-1]<=0
            start=t
        elseif abs(y[t])>abs(y[t-1])
            @assert minimum(sign(y[t])*sum(x[u+1:t]) for u=start:t-1)>=-1e-9
            adds+=1
        end
    end
    lo=minimum(spectrum(x,y))
    hi=objective_bound(m)
    @assert abs(hi-lo)<1e-5 && violation<1e-8
    (;y,lo,hi,violation,adds,status=termination_status(m),sec=solve_time(m))
end
function run44(g)
    file=joinpath(dest,"E044-$g.csv")
    lines=isfile(file) ? readlines(file) : ["e,i,H,method,status,lo,innerHi,innerGap,seconds,violation,adds,Vlo,Vhi,noAddUpper,lowerCost,upperCost"]
    for e in (39,40), row in readlines(joinpath(dest,"E0$e-$g.csv"))[2:end]
        f=split(row,',')
        i=parse(Int,f[1])
        n=parse(Int,f[4])
        H=parse(Float64,f[5])
        key="$e,$i,$H,"
        any(startswith(key),lines) && continue
        now()<deadline || return
        x=randn(Xoshiro(parse(Int,f[2])),n+2)
        @assert bytes2hex(sha256(reinterpret(UInt8,x)))==f[3]
        prev=read!(joinpath(dest,"E0$e-$i-$H.bin"),zeros(n))
        J=e==39 ? [0] : collect(-1:1)
        a=inner44(x,prev,J,H;ipm=false)
        vl,vh=parse.(Float64,f[7:8])
        up=parse(Float64,f[17])
        @assert a.lo<=up+1e-6
        atomic(io->write(io,a.y),joinpath(dest,"E044-$e-$i-$H.bin"))
        push!(lines,key*join(("default",a.status,a.lo,a.hi,a.hi-a.lo,a.sec,a.violation,a.adds,vl,vh,up,max(0.,1-up/vl),max(0.,1-a.lo/vh)),','))
        savepoint(file,lines)
        println(now()," ",key," ",1-a.lo/vh)
        flush(stdout)
    end
end
run44(parse(Int,only(ARGS)))
