include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
include("../src/fifoaudit.jl")
const old67=joinpath(out,"phase2")
function solve67(e,i,H,factor)
    n=e==39 ? 4096 : 2048
    J=e==39 ? (0:0) : (-1:1)
    f=split(only(filter(z->startswith(z,"$i,") && split(z,',')[5]==string(H),readlines(joinpath(old67,"E0$e-$(mod1(i,4)).csv")))),',')
    x=randn(Xoshiro(parse(Int,f[2])),n+2)
    @assert hash3(x)==f[3]
    w=parse.(Float64,f[12:14])
    g=[dot(w,view(x,t:t+2)) for t=1:n]
    prev=read!(joinpath(old67,"E0$e-$i-$H.bin"),zeros(n))
    side=[abs(y)<1e-7 ? 0 : Int(sign(y)) for y in prev]
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"primal_feasibility_tolerance",1e-9)
    set_attribute(m,"dual_feasibility_tolerance",1e-9)
    @variable(m,0<=a[1:n]<=1)
    @variable(m,v)
    for t=1:n
        cap=maximum(-side[t]*x[t+j+1] for j in J)
        if side[t]==0
            fix(a[t],0.;force=true)
        elseif cap>H
            set_upper_bound(a[t],H/cap)
        end
    end
    for j=-1:1
        @constraint(m,v<=sum(side[t]*x[t+j+1]*a[t] for t=1:n))
    end
    @objective(m,Max,v)
    y=round.(Int,prev*grid67)
    cuts=Set{Tuple{Int,Int,Int}}()
    blocked=falses(n)
    for it=1:80
        now()<limit3 || return nothing
        audit=exact67(x,y,J,H)
        if it>1 && isempty(audit.bad) && audit.d/audit.den<=H+1e-5
            if !audit.ok
                y=trunc.(Int,y*(H/(audit.d/audit.den)*(1-1e-6)))
                audit=exact67(x,y,J,H)
            end
            if isempty(audit.bad) && audit.ok
                return (;lo=audit.v/audit.den,y,it,cuts=length(cuts),locks=sum(blocked),sub=objective_value(m))
            end
        end
        for t in audit.bad
            if blocked[t] || factor*abs(y[t-1])*max(0,side[t-1]*g[t-1]) <= (abs(y[t])-abs(y[t-1]))*max(0,side[t]*g[t])
                fix(a[t-1],0.;force=true)
            else
                @constraint(m,a[t]<=a[t-1])
            end
            blocked[t]=true
        end
        for j in J
            e=peak=0.
            u=1
            for t=1:n
                e+=x[t+j+1]*y[t]/grid67
                if e>peak
                    peak=e
                    u=t+1
                elseif peak-e>H+1e-6 && !((j,u,t) in cuts)
                    push!(cuts,(j,u,t))
                    @constraint(m,sum(x[l+j+1]*side[l]*a[l] for l=u:t)>=-H)
                end
            end
        end
        optimize!(m)
        assert_is_solved_and_feasible(m)
        y=side.*round.(Int,grid67*clamp.(value.(a),0.,1.))
    end
    nothing
end
function run67(part,parts,factor)
    file=joinpath(phase3,"E067-$part-$factor.csv")
    for z in rows3("../phase2/E044-paired.csv")
        z.lo<.99z.Vhi && z.upper>=.99z.Vlo || continue
        e,i,H=Int(z.e),Int(z.i),z.H
        mod1(i,parts)==part || continue
        seen3(file,"$e,$i,$H") && continue
        now()<limit3 || return
        sec=@elapsed ans=solve67(e,i,H,factor)
        isnothing(ans) && error("iteration limit $e $i $H")
        (;lo,y,it,cuts,locks,sub)=ans
        @assert lo<=z.upper+1e-6
        checkpoint3(file,(;e,i,H,factor,lo,old=z.lo,upper=z.upper,target=.99z.Vhi,it,cuts,locks,sub,sec,q=join(y,':')))
        println((e,i,H,lo/z.Vhi,it,sec))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run67(parse(Int,ARGS[1]),parse(Int,ARGS[2]),parse(Float64,ARGS[3]))
