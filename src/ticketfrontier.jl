# Include after ticketaccount.jl. Units: 1/2 for E, d; 1/20 for s.
struct Edge83
    t::Ticket
    l::Int
    u::Int
    h::Int
    f::Int
    drop::Int
    tail::Int
    fixed::Int
    floating::Int
end

function edges83(x,kind)
    n=length(x)-2
    @assert kind in (:joint,:independent) && 3<=n<=64 && eltype(x)<:Integer
    p=cumsum([200-x[1];x])
    @assert minimum(p)>0 && maximum(abs,x)<=16
    ts=[Edge83[] for _=0:n]
    for w in accountbook(x,kind).items
        t=w.t
        t.b-t.a>=3 || continue
        need=typemin(Int)
        for (i,j) in timing(1,kind)
            a=t.a+i+2
            for k=a:t.b+j+2
                gain=2t.side*(p[k]-p[a])-1
                need=max(need,cld(47p[k],200)-gain)
            end
        end
        push!(ts[t.a+1],Edge83(t,w.l,w.u,w.h,w.f,-w.amount÷10,-w.tail÷10,47-w.hold,need))
    end
    ts
end

function setup83(ts,kind,g,H)
    n=length(ts)-1
    gap=2+2g
    adj=[Edge83[] for _=0:n]
    ub=zeros(Int,n+1)
    spread=kind==:joint ? 0 : 2
    for a=n-1:-1:0
        ub[a+1]=ub[a+2]
        for w in ts[a+1]
            len=w.t.b-a
            H&1!=0 && len-spread<4 && continue
            H&2!=0 && len+spread>9 && continue
            push!(adj[a+1],w)
            ub[a+1]=max(ub[a+1],w.l+ub[min(n,w.t.b+gap)+1])
        end
    end
    (;n,gap,adj,ub)
end

@inline function advance83(w,e,s,L,D)
    L==1 && e<w.fixed && return -1
    L==2 && e<w.floating && return -1
    D==0 && return 50
    s+10w.u>=0 || return -1
    if D==1
        w.drop<=5 || return -1
        return min(s+10w.l,50-10w.tail)
    end
    e+w.h>=0 || return -1
    min(s+10w.l,e+w.f)
end

function best83(net,L,D)
    (;n,gap,adj)=net
    levels=[Tuple{Int,Int,String}[] for _=0:n]
    push!(levels[1],(50,50,""))
    traded=false
    for i=1:n
        z=levels[i]
        sort!(z;rev=true)
        reserve=-1
        for (e,s,word) in z
            s>reserve || continue
            reserve=s
            push!(levels[i+1],(e,s,word))
            for w in adj[i]
                t=w.t
                next=advance83(w,e,s,L,D)
                next>=0 || continue
                traded=true
                w.l>0 || continue
                j=min(n,t.b+gap)+1
                push!(levels[j],(e+w.l,next,string(word,isempty(word) ? "" : "|",t.a,":",t.b,":",t.side)))
            end
        end
    end
    e,_,word=maximum(last(levels))
    e-50,traded,isempty(word) ? "empty" : word
end

struct Range83
    count::Int128
    minN::Int
    maxN::Int
    minA::Int
    maxA::Int
    minDD::Int
    maxDD::Int
end
function merge83!(dict,key,b)
    a=get(dict,key,nothing)
    dict[key]=isnothing(a) ? b : Range83(a.count+b.count,min(a.minN,b.minN),max(a.maxN,b.maxN),
        min(a.minA,b.minA),max(a.maxA,b.maxA),min(a.minDD,b.minDD),max(a.maxDD,b.maxDD))
end

function near83(net,L,D,V)
    (;n,gap,adj,ub)=net
    goal=50+cld(19V,20)
    levels=[Dict{NTuple{3,Int},Range83}() for _=0:n]
    levels[1][(50,50,0)]=Range83(1,0,0,0,0,0,0)
    for i=1:n
        for ((e,s,d),a) in levels[i]
            e+ub[i+1]>=goal && merge83!(levels[i+1],(e,s,d),a)
            for w in adj[i]
                t=w.t
                j=min(n,t.b+gap)+1
                e+w.l+ub[j]>=goal || continue
                ns=advance83(w,e,s,L,D)
                ns>=0 || continue
                len=t.b-t.a
                dd=max(d-w.u,w.drop)
                b=Range83(a.count,a.minN+1,a.maxN+1,a.minA+len,a.maxA+len,max(a.minDD,dd),max(a.maxDD,dd))
                merge83!(levels[j],(e+w.l,ns,max(d-w.l,w.tail)),b)
            end
        end
    end
    @assert maximum(first,keys(last(levels)))==50+V
    res=Dict{Int,Range83}()
    for v in values(last(levels))
        merge83!(res,1,v)
    end
    res[1]
end
