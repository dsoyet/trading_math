# p[pad+1] is the core boundary 0. No exposure outside reserved intervals.
struct Ticket
    a::Int
    b::Int
    side::Int
    low::Float64
    flip::Float64
    avg::Float64
    original::Float64
end
const timings=(:exact,:joint,:entry,:exit,:delay,:early,:independent)
function timing(k,kind)
    @assert k>=0 && kind in timings
    kind==:exact && return [(0,0)]
    J=kind==:delay ? (0:k) : kind==:early ? (-k:0) : (-k:k)
    kind==:joint && return [(j,j) for j in J]
    kind==:entry && return [(j,0) for j in J]
    kind==:exit && return [(0,j) for j in J]
    [(i,j) for i in J for j in J]
end
function ticketbook(x,pad,E,c;space=0,mindur=1,maxdur=length(x))
    n=length(x)-2pad
    @assert n>=1 && pad>=0 && (0,0) in E && all(max(abs(u),abs(v))<=pad for (u,v) in E)
    @assert c>=0 && space>=0 && mindur>=1 && all(isfinite,x)
    gap=max(space,maximum(last,E)-minimum(first,E))
    L=max(mindur,1+maximum(u-v for (u,v) in E))
    p=cumsum([0.;x])
    prices(t)=p[t+pad+1]
    tickets=Ticket[]
    for b=L:n,a=max(0,b-maxdur):b-L
        minp,maxp,total=Inf,-Inf,0.
        for (u,v) in E
            gain=prices(b+v)-prices(a+u)
            minp,maxp,total=min(minp,gain),max(maxp,gain),total+gain
        end
        y=prices(b)-prices(a)
        long=minp-2c
        short=-maxp-2c
        push!(tickets,Ticket(a,b,1,long,short,total/length(E)-2c,y-2c))
        push!(tickets,Ticket(a,b,-1,short,long,-total/length(E)-2c,-y-2c))
    end
    (;tickets,n,gap,L,c)
end
damage(t,mode)=mode==:miss ? max(0.,t.low) : mode==:flip ? max(0.,t.low-t.flip) : error("mode")
function ticketvalue(ts,k,mode)
    drops=sort!([damage(t,mode) for t in ts];rev=true)
    sum(t->t.low,ts;init=0.)-sum(@view drops[1:min(k,end)])
end
function ticketsolve(B,k=0,mode=:miss;expected=false,miss=0.,flip=0.)
    @assert k>=0 && mode in (:miss,:flip) && 0<=miss<=1 && 0<=flip<=1
    @assert expected ? k==0 : miss==flip==0.
    (;n,tickets,gap,c)=B
    gains=expected ? [(1-miss)*((1-2flip)*(t.avg+2c)-2c) for t in tickets] : [t.low for t in tickets]
    ids=findall(>(0.),gains)
    D=k==0 ? zeros(length(tickets)) : [damage(t,mode) for t in tickets]
    levels=sort!(unique!([0.;D[ids]]))
    V=zeros(n+1)
    trace=zeros(Int,n+1)
    best=0.
    chosen=Int[]
    theta=0.
    for z in levels
        V[end]=0.
        i=1
        for b=1:n
            V[b+1]=V[b]
            trace[b+1]=0
            while i<=length(ids) && tickets[ids[i]].b==b
                j=ids[i]
                v=V[1+max(0,tickets[j].a-gap)]+(gains[j]-max(0.,D[j]-z))
                if v>V[b+1]
                    trace[b+1]=j
                    V[b+1]=v
                end
                i+=1
            end
        end
        if V[end]-k*z>best
            best=V[end]-k*z
            theta=z
            empty!(chosen)
            b=n
            while b>0
                j=trace[b+1]
                if j==0
                    b-=1
                else
                    push!(chosen,j)
                    b=tickets[j].a-gap
                end
            end
            reverse!(chosen)
        end
    end
    ts=tickets[chosen]
    value=expected ? sum(gains[chosen]) : ticketvalue(ts,k,mode)
    @assert all(ts[i].b+gap<=ts[i+1].a for i=1:length(ts)-1)
    @assert abs(value-best)<=1e-8*max(1.,abs(value))
    (;v=value,upper=best,theta,ts)
end
ticketword(ts)=join((join((t.a,t.b,t.side),':') for t in ts),'|')
