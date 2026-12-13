const principles=(:P001,:P006,:P006L,:P008,:P010,:P012)
# x contains the previous increment, followed by the unshifted core.
function observed(x,q,rule)
    @assert length(x)==length(q)+1 && rule in principles
    n=length(q)
    entries=0
    gross=0.
    age=0
    for t=1:n
        q[t]==0 && continue
        fresh=t==1 || q[t]*q[t-1]<=0
        if fresh
            entries+=1
            age=0
            gross=0.
        elseif rule==:P012 && gross<=-1.5
            return false
        end
        age+=1
        gross+=q[t]*x[t+1]
        rule==:P010 && age>5 && return false
        rule==:P008 && entries>3 && return false
        (rule==:P001 || (rule==:P006 && fresh)) && q[t]*x[t]<=0 && return false
        rule==:P006L && fresh && q[t]*x[t]>=0 && return false
    end
    true
end
function covering(x,h,rule,yes)
    function impose(model,state,entries)
        n=size(state,1)
        if rule==:P008
            if yes
                @constraint(model,sum(entries)<=3)
            else
                @constraint(model,sum(entries)>=4)
            end
        elseif rule in (:P001,:P006,:P006L)
            z=rule==:P001 ? state : entries
            orientation=rule==:P006L ? -1 : 1
            forbidden=[z[t,j] for t=1:n for j=1:2 if orientation*(3-2j)*x[t]<=0]
            if yes
                @constraint(model,sum(forbidden)==0)
            else
                @constraint(model,sum(forbidden)>=1)
            end
        else
            # A violation is an entry at i followed by the identical direction
            # through day b+1, with b the trigger date for this entry.
            hit=VariableRef[]
            for i=1:n-1,j=1:2
                b=if rule==:P010
                    i+4
                else
                    z=findfirst(<=( -1.5),cumsum((3-2j)*h.cap.*x[i+1:n]))
                    isnothing(z) ? n : i+z-1
                end
                b>=n && continue
                miss=1-entries[i,j]+sum(1-state[t,j] for t=i+1:b+1)
                if yes
                    @constraint(model,miss>=1)
                else
                    y=@variable(model,binary=true)
                    @constraint(model,y<=entries[i,j])
                    @constraint(model,miss<=(b-i+2)*(1-y))
                    push!(hit,y)
                end
            end
            if !yes
                @constraint(model,sum(hit)>=1)
            end
        end
    end
end
