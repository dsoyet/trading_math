include("E187.jl")
function arrival191(n)
    j=findfirst(t->8count_ones(n%(1<<t))-4t>=8,1:6)
    something(j,0)
end
function prior191(kind)
    out=zeros(Int,64)
    for b in (-1,1)
        raw=[weight187(6,n,b,false) for n in 0:63]
        w=copy(raw)*3603600
        if kind==:wrong
            w=b==1 ? w.÷3 : w.*3
        elseif kind in (:early,:late,:large,:small)
            timing=kind in (:early,:late)
            for group in (timing ? (4,) : (2,4))
                ids=[n+1 for n in 0:63 if (timing ? count_ones(n)==group : arrival191(n)==group && count_ones(n)>=4)]
                dst=filter(ids) do i
                    n=i-1
                    timing ? (arrival191(n)<=4)==(kind==:early) : (count_ones(n)>4)==(kind==:large)
                end
                src=setdiff(ids,dst)
                # Move 90 percent of each source mass to a uniform destination.
                amount=3243240sum(raw[src])
                w[src].-=3243240raw[src]
                @assert amount%length(dst)==0
                w[dst].+=amount÷length(dst)
            end
        end
        out .+= w
    end
    @assert sum(out)==3603600*16384 && minimum(out)>0
    out
end
function extra187()
    a=IOBuffer()
    println(a,"schedule,preNews,good,bad,mean,hitHalfUnits")
    # Flat quotes within the execution bands. Last signal observed at t=4.
    for (name,orders) in (("price",[0,1,2,3]),("defer",[0,1,2,4]),("gap",[0,2,4]),("once",[0,0,0]))
        pnl=map((7,-1)) do y
            sum(2*(y-3+min(t,3)-2) for t in orders if t<4 || y>0)
        end
        @assert minimum(pnl)>=-40
        println(a,join((name,2count(<(4),orders),pnl...,sum(pnl)÷2,count(>=(24),pnl)),","))
    end
    b=IOBuffer()
    println(b,"H,K,side,rule,belief,subjectiveDen,subjectiveHit,trueDen,trueMin,trueMax,trueHit")
    for h in (4,6), k in 0:1, r in (false,true), rule in (:free,:once,:gap), kind in (:base,:wrong,:early,:late,:large,:small)
        allw=prior191(kind)
        w=[sum(allw[i:2^h:end]) for i in 1:2^h]
        c=Tree187(h,k,r,rule,9,false,24,w)
        x=solve187(c)
        # Evaluate chosen policy on the original measure by tracking true mass in field 4.
        bounds=map((-1,1)) do sign
            w2=[16385*w[n+1]+sign*weight187(h,n,0,false) for n in 0:2^h-1]
            solve187(Tree187(h,k,r,rule,9,false,24,w2))[4]
        end
        @assert bounds[1]<=x[4]<=bounds[2]
        println(b,join((h,k,r ? "R" : "L",rule,kind,sum(w),x[1],den187(h,false),bounds...,x[4]),","))
    end
    (String(take!(a)),String(take!(b)))
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,s) in enumerate(extra187())
        write(joinpath(@__DIR__,"../results/E$(189+i).csv"),s)
    end
end
