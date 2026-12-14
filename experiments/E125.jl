include("E122.jl")
function brute125(x,kind,plan)
    u=zeros(Int,67)
    A=0
    profit=typemax(Int)
    for js in Iterators.product(fill(timing(1,kind),length(plan))...)
        y=peak=area=held=0
        for t=-1:65
            t>=0 && (y+=2held*x[t+1])
            peak=max(y,peak)
            for j in eachindex(plan)
                a,b,s=plan[j]
                if t==b+js[j][2]
                    held=0
                    y-=1
                end
                if t==a+js[j][1]
                    held=s
                    y-=1
                end
            end
            area+=peak-y
            u[t+2]=max(u[t+2],peak-y)
        end
        profit=min(profit,y)
        A=max(A,area)
    end
    A,sum(u),profit
end
function area125(x,kind,plan)
    states=Dict(0=>0)
    support=zeros(Int,68)
    start=-1
    profit=U=0
    for i=1:length(plan)+1
        empty=i>length(plan)
        a,b,s=empty ? (66,66,0) : plan[i]
        stop=empty ? 65 : b+1
        len=stop-start+1
        len==0 && break
        next=Dict{Int,Int}()
        H=fill(-10^9,length(support)-len)
        envelope=zeros(Int,len)
        value=typemax(Int)
        for (u,v) in (empty ? [(0,0)] : timing(1,kind))
            z=zeros(Int,len)
            m=zeros(Int,len)
            y=peak=0
            for t=start:stop
                if t==a+u
                    y-=1
                elseif a+u<t<=b+v
                    y+=2s*x[t+1]
                    peak=max(peak,y)
                    t==b+v && (y-=1)
                end
                z[t-start+1]=y
                m[t-start+1]=peak
            end
            # Direct propagation over all distinct initial deficits.
            for (d,area) in states
                total=area
                for t=1:len
                    r=max(d,m[t])-z[t]
                    total+=r
                    envelope[t]=max(envelope[t],r)
                end
                r=max(d,peak)-y
                next[r]=max(get(next,r,0),total)
            end
            # T135, without the state dictionary.
            ck=-sum(z)
            c=ck
            prior=support[len+1]+c
            for t=len:-1:1
                c+=m[t]
                prior=max(prior,support[t]+c)
            end
            for j in eachindex(H)
                H[j]=max(H[j],max(support[j+len]+ck,prior+(j-1)*peak)-(j-1)*y)
            end
            value=min(value,y)
        end
        @assert all(H[j]==maximum(a0+(j-1)*d0 for (d0,a0) in next) for j in eachindex(H))
        U+=sum(envelope)
        profit+=value
        support=H
        states=next
        start=stop+1
    end
    only(support),U,profit
end
function case125(z)
    kind=Symbol(z.kind)
    x=d053(z.i,z.side)
    words,_=near122(z)
    checked=false
    data=NamedTuple[]
    for word in words
        plan=[Tuple(parse.(Int,split(s,':'))) for s in split(word,'|')]
        r=area125(x,kind,plan)
        if !checked && length(plan)<=4
            @assert r==brute125(x,kind,plan)
            checked=true
        end
        A,U,g=r
        @assert A<=U && 19z.lower<=20g<=20z.lower
        push!(data,(;word,A,U,g))
    end
    rows=NamedTuple[]
    for pct in (100,95)
        a=filter(t->100t.g>=pct*z.lower,data)
        b=argmin(t->t.A,a)
        c=argmin(t->t.U,a)
        rev=sum(t.A<s.A && t.U>s.U for t in a for s in a)
        push!(rows,(;z.i,z.side,z.kind,z.D,pct,z.lower,count=length(a),area=b.A,envelope=c.U,
            excess=count(t->t.U>t.A,a),maxgap=maximum(t.U-t.A for t in a),rev,
            bestA=b.word,bestU=c.word,checked=Int(checked),status="EXACT"))
    end
    rows
end
function run125(;audit=false)
    path=joinpath(phase3,"E125.csv")
    rows=NamedTuple[]
    for z in rows3("E083.csv")
        z.g==1 && z.H==3 && z.L==2 && z.D>0 && z.lower>0 || continue
        !audit && now()>=limit3 && return
        !audit && seen3(path,"$(z.i),$(z.side),$(z.kind),$(z.D),95") && continue
        part=case125(z)
        if audit
            append!(rows,part)
        else
            atomic(path) do io
                isfile(path) ? write(io,read(path)) : println(io,join(keys(first(part)),','))
                for r in part
                    println(io,join(values(r),','))
                end
            end
        end
    end
    audit && write3("E125.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run125()
