include("E139.jl")
function search141(i,src,x;extended=false,slack=5e-7,pool=false,keep=false,forward=false,firstpool=false,radius=-1)
    n=4096
    H=.25
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"random_seed",0)
    set_attribute(m,"dual_feasibility_tolerance",1e-9)
    set_attribute(m,"primal_feasibility_tolerance",1e-9)
    set_time_limit_sec(m,10.)
    @variable(m,-1<=a[1:n]<=1)
    @variable(m,0<=d[0:n]<=H)
    fix(d[0],0.;force=true)
    @constraint(m,[t=1:n],d[t]>=d[t-1]-x[t+1]*a[t])
    @variable(m,v)
    @constraint(m,[j=-1:1],v<=sum(x[t+j+1]*a[t] for t=1:n))
    @objective(m,Max,v)
    y=parse.(Int,split(src.q,':'))
    best=exact67(x,y,0:0,H).v
    cnt=0
    failed=0
    trace=String[]
    bank=Dict{Tuple{Int,Int,Int},ConstraintRef}()
    active=Set{Tuple{Int,Int,Int}}()
    function activate(key)
        key in active && return
        t,s,k=key
        if !haskey(bank,key)
            u=k==0 ? s*a[t-1] : s*(a[t]-a[t-1])
            bank[key]=@constraint(m,u<=0)
        else
            set_normalized_rhs(bank[key],0.)
        end
        push!(active,key)
    end
    function off(key)
        set_normalized_rhs(bank[key],2.)
        delete!(active,key)
    end
    function solve()
        now()+Second(15)<limit3 || error("deadline")
        optimize!(m)
        cnt+=1
        if pool && termination_status(m)==MOI.INFEASIBLE
            failed+=1
            return -Inf
        end
        assert_is_solved_and_feasible(m)
        objective_value(m)
    end
    readq()=round.(Int,grid67*(1-slack)*clamp.(value.(a),-1.,1.))
    function protect(t,s,j,mask)
        j>1 && activate((j,s,0))
        for u=j+1:t-1
            if mask[u]
                if s*y[u-1]<0 && s*y[u]<=0
                    activate((u+1,s,0))
                else
                    activate((u,s,1))
                end
            end
        end
    end
    function losses(t,s,j)
        v=falses(n)
        total=Int128(0)
        for u=t-1:-1:j
            total+=s*Int128(x[u+1]*priceunit67)
            v[u]=total<0
        end
        v
    end
    function profitable(t,s,j,mask)
        all(!mask[u] || (u>j && s*y[u]<=s*y[u-1]) for u=j:t-1)
    end
    function repair(q)
        old=length(active)
        for t in exact67(x,q,0:0,H).bad
            s=sign(q[t])
            if s*y[t-1]<=0
                activate((t,s,0))
            elseif s*y[t]<=s*y[t-1]
                activate((t,s,1))
            elseif extended
                j=t-1
                while j>1 && s*y[j-1]>0
                    j-=1
                end
                mask=losses(t,s,j)
                profitable(t,s,j,mask) && protect(t,s,j,mask)
            end
        end
        length(active)>old
    end
    q=round.(Int,grid67*read!(joinpath(old67,"E039-$i-$H.bin"),zeros(n)))
    held=Set{Tuple{Int,Int}}()
    for _=1:40
        repair(q)
        for t in exact67(x,q,0:0,H).bad
            s=sign(q[t])
            s*y[t]>s*y[t-1]>0 || continue
            (t,s) in held && continue
            push!(held,(t,s))
            j=t-1
            while j>1 && s*y[j-1]>0
                j-=1
            end
            extended && profitable(t,s,j,losses(t,s,j)) && continue
            j>1 && @constraint(m,s*a[j-1]<=0)
            z=@variable(m,lower_bound=0)
            @constraint(m,[l=j:t-1],a[l]==(y[l]/grid67)*z)
        end
        solve()
        q=readq()
        b=exact67(x,q,0:0,H)
        if isempty(b.bad)
            if b.ok && b.v>best
                y=q
                best=b.v
            end
            break
        end
    end
    if slack!=5e-7
        for h0 in (5e-7,slack)
            chk=exact67(x,round.(Int,grid67*(1-h0)*clamp.(value.(a),-1.,1.)),0:0,H)
            push!(trace,"GRID:$h0:$(length(chk.bad)):$(chk.ok):$(chk.d/chk.den)")
        end
    end
    todo=sort([key for key in active if abs(dual(bank[key]))>1e-9])
    push!(trace,"ROOT:$(length(todo)):$(objective_value(m))")
    pool && !forward && reverse!(todo)
    hits=Dict{Int,Int}()
    for key in todo
        key in active || continue
        t,s,k=key
        cases=[k-1] # -1 = no increase, 0 = nonpositive prior
        for h=2:min(extended ? 10 : 5,t-1)
            sum(s*x[l+1] for l=t-h:t-1)>0 && push!(cases,h)
        end
        if pool
            (firstpool ? prepend! : append!)(cases,100 .+ collect(2:min(10,t-1)))
        end
        if radius>=0
            for h=2:min(10,t-1)
                sum(s*x[l+1] for l=t-h:t-2)>0 && pushfirst!(cases,200+h)
            end
        end
        for mode in cases
            prev=copy(active)
            off(key)
            extra=ConstraintRef[]
            if pool && mode>=2
                h=mod(mode,100)
                for u in prev
                    t-h<=u[1]<t && off(u)
                end
            end
            if radius>0
                for u in prev
                    abs(t-u[1])<=radius && off(u)
                end
            end
            if mode>=200
                j=t-(mode-200)
                j>1 && activate((j,s,0))
                activate((t-1,-s,0))
                for l=j+1:t-2
                    activate((l,s,1))
                end
                activate((t-1,-s,1))
                u0=sum(s*x[l+1] for l=j:t-2)
                push!(extra,@constraint(m,u0*s*a[t-2]+x[t]*a[t-1]>=2e-6))
            elseif mode>=100
                j=t-(mode-100)
                j>1 && activate((j,s,0))
                activate((j+1,-s,0))
                for l=j:t-1
                    l>j && activate((l,-s,1))
                    margin=l==t-1 ? 2e-6 : 0.
                    push!(extra,@constraint(m,sum(s*x[u+1]*a[u] for u=j:l)>=margin))
                end
            elseif mode<=0
                activate((t,s,-mode))
            elseif extended
                protect(t,s,t-mode,losses(t,s,t-mode))
            else
                t>mode+1 && activate((t-mode,s,0))
                for u=t-mode+1:t-1
                    activate((u,s,1))
                end
                activate((t,-s,0))
            end
            accept=false
            for _=1:8
                val=solve()
                val*(1-slack)+1e-6<=best/(grid67*priceunit67) && break
                q=readq()
                z=exact67(x,q,0:0,H)
                if isempty(z.bad)
                    if z.ok && z.v>best
                        y=q
                        best=z.v
                        push!(trace,"$t:$s:$mode:$val")
                        accept=true
                    end
                    break
                end
                vbad=first(z.bad)
                hits[vbad]=get(hits,vbad,0)+1
                repair(q) || break
            end
            for r in extra
                (accept && keep) || set_normalized_rhs(r,-200.)
            end
            accept && break
            for u in setdiff(active,prev)
                off(u)
            end
            for u in setdiff(prev,active)
                activate(u)
            end
        end
    end
    if radius>=0
        push!(trace,"LOCKS:$(length(held)):HITS:"*join(["$j:$(hits[j])" for j in first(sort(collect(keys(hits));by=j->(-hits[j],j)),5)],'|'))
    end
    push!(trace,"OPTIMAL_SUBPROBLEMS:$(cnt-failed)")
    pool && push!(trace,"INFEASIBLE:$failed")
    y,join(trace,'|')
end
function run141(ids)
    for i in ids
        path=joinpath(phase3,"E141-$(mod1(i,4)).csv")
        seen3(path,"$i,0.25") && continue
        now()+Minute(6)<limit3 || return
        src=only(t for t in rows3("E140.csv") if t.i==i && t.pass=="unresolved")
        x=randn(Xoshiro(2110000+i),4098)
        ans=search141(i,src,x)
        z=witness139(i,src,x,ans)
        checkpoint3(path,z)
        println((i,z.lo-z.old,z.target-z.lo,z.pass,z.trace))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run141(parse.(Int,ARGS))
