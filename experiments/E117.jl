include("E081.jl")
function all117()
    a=[(i,j,s) for i=0:12 for j=i+3:min(i+8,12) for s in (-1,1)]
    p=[NTuple{3,Int}[]]
    append!(p,[[t] for t in a])
    append!(p,[[u,v] for u in a for v in a if u[2]+4<=v[1]])
    p
end
function play117(x,plan,shifts,sizes)
    e=held=0
    net=[e]
    pos=[held]
    for t=-1:13
        t>=0 && (e+=2x[t+1]*held)
        push!(net,e)
        push!(pos,abs(held))
        for act in (2,1)
            for (j,ticket) in enumerate(plan)
                ticket[act]+shifts[j]==t || continue
                e-=sizes[j]
                held=act==1 ? sizes[j]*ticket[3] : 0
            end
            push!(net,e)
            push!(pos,abs(held))
        end
    end
    @assert held==0
    net,pos
end
function state117(x,plan,sizes=ones(Int,length(plan)))
    cost=Int[]
    gain=typemax(Int)
    for shifts in Iterators.product(fill(-1:1,length(plan))...)
        e,h=play117(x,plan,shifts,sizes)
        v=47h-e
        for i in eachindex(e),j=i:length(e)
            push!(v,e[i]-e[j]+44)
        end
        isempty(cost) ? (cost=v) : (cost.=max.(cost,v))
        gain=min(gain,last(e))
    end
    (;gain,cost)
end
function interval117(u,v)
    a=0//1
    b=1//1
    for i in eachindex(u)
        y,z=u[i],v[i]
        if y>50
            z>50 && return nothing
            b=min(b,(50-z)//(y-z))
        elseif z>50
            a=max(a,(z-50)//(z-y))
        end
        a>b && return nothing
    end
    a,b
end
function single117(x,plans,k)
    value=0
    for p in plans
        for units in Iterators.product(fill(1:k,length(p))...)
            r=state117(x,p,units)
            nevents=46
            maximum(r.cost[1:nevents])<=50k || continue
            maximum(r.cost[nevents+1:end])<=44+6k || continue
            value=max(value,r.gain)
        end
    end
    value
end
function replay117(x,p,q,k,w)
    gain=typemax(Int)
    for u in Iterators.product(fill(-1:1,length(p))...),v in Iterators.product(fill(-1:1,length(q))...)
        a,h=play117(x,p,u,fill(w,length(p)))
        b,g=play117(x,q,v,fill(k-w,length(q)))
        e=50k .+ a .+ b
        @assert all(e .>=47 .* (h.+g))
        @assert maximum(accumulate(max,e).-e)<=6k
        gain=min(gain,last(e)-50k)
    end
    gain
end
word117(plan)=isempty(plan) ? "empty" : join((join(x,':') for x in plan),'|')
function run117()
    x=d051(171131)
    plans=all117()
    states=[state117(x,p) for p in plans]
    @assert maximum(z.gain for z in states)==8
    @assert Set(word117(plans[i]) for i in eachindex(states) if states[i].gain==8)==Set(["0:6:-1","0:8:-1","1:9:-1"])
    weights=NamedTuple[]
    for i in eachindex(states),j=1:i
        z=interval117(states[i].cost,states[j].cost)
        isnothing(z) && continue
        a,b=z
        push!(weights,(;i,j,a,b))
    end
    rows=NamedTuple[]
    for k=1:32
        best=-1
        witness=(0,0,0)
        for (;i,j,a,b) in weights
            lo=ceil(Int,k*a)
            hi=floor(Int,k*b)
            lo>hi && continue
            w=states[i].gain>states[j].gain ? hi : lo
            y=w*states[i].gain+(k-w)*states[j].gain
            if y>best
                best=y
                witness=(i,j,w)
            end
        end
        i,j,w=witness
        p,q=plans[i],plans[j]
        @assert replay117(x,p,q,k,w)==best
        one=single117(x,plans,k)
        @assert one==max(6k,8fld(25k,26),8fld(6k,7))
        @assert best<=8k && (isodd(k) || best==8k)
        push!(rows,(;k,single=one,double=best,w,first=word117(p),second=word117(q),plans=length(plans),intervals=length(weights),status="EXACT"))
    end
    write3("E117.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run117()
