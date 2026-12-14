include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
function brute124(m,kind)
    Q=m^m
    x=[0,0,0,3Q,-Q,0,0]
    tickets=[(1,5)]
    for i=1:m
        s=length(x)
        d=m^(m+1-i)
        append!(x,zeros(Int,m^i+3))
        x[s+2]=d-d÷m
        x[end-1]=d
        push!(tickets,(s+1,s+m^i+1))
    end
    worst=zeros(Int,length(x))
    area=0
    gain=typemax(Int)
    for shifts in Iterators.product(fill(timing(1,kind),length(tickets))...)
        e=peak=a=t=0
        for (ticket,shift) in zip(tickets,shifts)
            left,right=ticket.+shift
            while t<=right
                t>left && (e+=x[t+1])
                peak=max(peak,e)
                a+=peak-e
                worst[t+1]=max(worst[t+1],peak-e)
                t+=1
            end
        end
        for j=t+1:length(x)
            a+=peak-e
            worst[j]=max(worst[j],peak-e)
        end
        gain=min(gain,e)
        area=max(area,a)
    end
    (area,sum(worst),maximum(worst),gain,length(x))
end
function case124(m,kind)
    Q=big(m)^m
    n=big(7)
    states=Dict(Q=>3Q)
    envelope=3Q
    gain=2Q
    width=1
    for i=1:m
        L=big(m)^i
        d=big(m)^(m+1-i)
        n+=L+3
        following=Dict{BigInt,BigInt}()
        lo=top=tail=big(0)
        profit=2d
        for (r,a) in states,(u,v) in timing(1,kind)
            first=u== -1 ? d-d÷m : big(0)
            second=v== -1 ? big(0) : d
            mid=max(0,r-first)
            final=max(0,mid-second)
            lo=max(lo,r)
            top=max(top,mid)
            tail=max(tail,final)
            profit=min(profit,first+second)
            following[final]=max(get(following,final,big(0)),a+r+L*mid+2final)
        end
        envelope+=lo+L*top+2tail
        gain+=profit
        states=Dict{BigInt,BigInt}()
        best=big(-1)
        for key in sort(collect(keys(following));rev=true)
            following[key]>best || continue
            states[key]=best=following[key]
        end
        width=max(width,length(states))
    end
    area=maximum(values(states))
    if m<=4
        @assert brute124(m,kind)==(area,envelope,Q,gain,n)
    end
    if kind==:independent
        @assert area==envelope==Q*(n-4)
    else
        @assert envelope>=m^2*Q && area<=(2m+8)*Q
    end
    (;m,kind,n,Q,area,envelope,peak=Q,gain,width,status="EXACT")
end
function run124()
    rows=[case124(m,kind) for m in [3:16;24;32;64;128] for kind in (:joint,:independent)]
    println([(r.m,r.kind,r.width,Float64(r.envelope/r.area)) for r in rows if r.m in (3,16,128)])
    write3("E124.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run124()
