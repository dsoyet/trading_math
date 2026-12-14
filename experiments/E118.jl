include("E117.jl")
function window118(u,v)
    lower=0//1
    upper=1//1
    for (a,b) in zip(u,v)
        if a==b
            b>50 && return nothing
        elseif a>b
            upper=min(upper,(50-b)//(a-b))
        else
            lower=max(lower,(50-b)//(a-b))
        end
    end
    lower<=upper ? (lower,upper) : nothing
end
function run118()
    x=d051(171131)
    plans=all117()
    states=[state117(x,p) for p in plans]
    pairs=NamedTuple[]
    for i in eachindex(states),j=1:i
        a,b=states[i],states[j]
        z=window118(a.cost,b.cost)
        @assert z==interval117(a.cost,b.cost)
        isnothing(z) && continue
        lo,hi=z
        r=lo==hi ? denominator(lo) : 1
        w=a.gain>b.gain ? hi : lo
        best=w*a.gain+(1-w)*b.gain
        @assert replay117(x,plans[i],plans[j],denominator(w),numerator(w))==best*denominator(w)
        push!(pairs,(;r,i,j,lo,hi,w,best))
    end
    @assert length(pairs)==3259
    summary=NamedTuple[]
    for (r,zs) in groups3(z->z.r,pairs)
        z=argmax(y->y.best,zs)
        println((r,length(zs),z.best))
        @assert r%2==0 || z.best<=102//13
        @assert r!=1 || z.best==102//13
        push!(summary,(;r,count=length(zs),points=count(t->t.lo==t.hi,zs),first=word117(plans[z.i]),
            second=word117(plans[z.j]),z.lo,z.hi,z.w,z.best,status="EXACT"))
    end
    original=rows3("E117.csv")
    rows=NamedTuple[]
    tail=[99,101,999,1001,9999,10001]
    for k in sort([1:32;tail;tail.+1])
        value=0
        for z in pairs
            a=ceil(Int,k*z.lo)
            b=floor(Int,k*z.hi)
            a>b && continue
            value=max(value,maximum(states[z.i].gain*w+states[z.j].gain*(k-w) for w in (a,b)))
        end
        if k<=32
            @assert original[k].double==value
        end
        @assert iseven(k) ? value==8k : value*13<=102k
        cash=8*(k-k%2)
        for i=-1:1,j=-1:1
            a,h=play117(x,[(0,6,-1)],(i,),(k÷2,))
            b,g=play117(x,[(1,9,-1)],(j,),(k÷2,))
            e=50k .+ a .+ b
            @assert all(e .>= 47 .* (h.+g)) && maximum(accumulate(max,e).-e)<=6k && last(e)-50k>=cash
        end
        push!(rows,(;k,value,cashLower=cash,status="EXACT"))
    end
    write3("E118.csv",summary)
    write3("E118-grid.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run118()
