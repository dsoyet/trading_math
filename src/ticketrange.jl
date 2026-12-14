# Integer ticket weights, exact histograms, in-order enumeration using suffix bounds.
const ticketfeatures=(:net,:active,:turn,:holding,:win,:payoff,:concentration,:loss,:durationdiff,:entry,:trend)
function ticketstat(x,pad,ts)
    n=length(x)-2pad
    N=length(ts)
    net=active=loss=entry=trend=nw=nl=tw=tl=gl=0
    wins=Int[]
    for o in ts
        (;a,b,side)=o
        active+=b-a
        net+=side*(b-a)
        entry+=side*x[pad+a]>0
        y=0
        for t=a+1:b
            trend+=side*x[pad+t-1]>0
            y+=side*x[pad+t]
            t<b && (loss=max(loss,-y))
        end
        if o.original>0
            nw+=1
            tw+=b-a
            push!(wins,Int(o.original))
        elseif o.original<0
            nl+=1
            tl+=b-a
            gl-=Int(o.original)
        end
    end
    sort!(wins;rev=true)
    gw=sum(wins)
    two=nw>0 && nl>0
    (net//n,active//n,2N//1,active//N,nw//N,two ? gw*nl//(gl*nw) : missing,
        nw>0 ? sum(wins[1:min(nw,cld(N,5))])//gw : missing,loss//1,
        two ? tw//nw-tl//nl : missing,entry//N,trend//active)
end
function ticketints(B,x,pad,E,goal)
    @assert goal in (:worst,:avg,:nominal) && isinteger(2B.c) && pad>=1
    # Integer recomputation avoids rounding expected weights near a threshold.
    p=cumsum([0;x])
    function pay(t)
        z=[t.side*(p[t.b+v+pad+1]-p[t.a+u+pad+1])-Int(2B.c) for (u,v) in E]
        goal==:worst ? minimum(z) : goal==:avg ? sum(z) : Int(t.original)
    end
    pay.(B.tickets)
end
function tickethist(B,g)
    n=B.n
    hist=[Dict(0=>1) for t=0:n+B.gap]
    ids=[Int[] for t=0:n]
    for j in eachindex(g)
        push!(ids[B.tickets[j].a+1],j)
    end
    for t=n:-1:1
        h=copy(hist[t+1])
        for j in ids[t]
            for (r,a) in hist[B.tickets[j].b+B.gap+1]
                k=r+g[j]
                h[k]=Base.Checked.checked_add(get(h,k,0),a)
            end
        end
        hist[t]=h
    end
    hist[1]
end
function ticketbounds(B,x,pad,g,levels;prune=true)
    n=B.n
    suffix=zeros(Int,n+B.gap+1)
    ids=[Int[] for i=0:n]
    for (j,t) in enumerate(B.tickets)
        push!(ids[t.a+1],j)
    end
    for t=n:-1:1
        suffix[t]=suffix[t+1]
        for j in ids[t]
            suffix[t]=max(suffix[t],g[j]+suffix[B.tickets[j].b+B.gap+1])
        end
    end
    V=suffix[1]
    count=zeros(Int,length(levels))
    defined=zeros(Int,length(levels),length(ticketfeatures))
    low=fill(typemax(Int)//1,size(defined))
    high=fill(typemin(Int)//1,size(defined))
    lower=fill("",size(defined))
    upper=fill("",size(defined))
    ts=Ticket[]
    cutoff=minimum(levels)*V
    function visit(t,y)
        if 1000y>=cutoff
            stat=ticketstat(x,pad,ts)
            for (i,h) in enumerate(levels)
                1000y<h*V && continue
                count[i]+=1
                for (j,v) in enumerate(stat)
                    ismissing(v) && continue
                    defined[i,j]+=1
                    if v<low[i,j]
                        low[i,j]=v
                        lower[i,j]=ticketword(ts)
                    end
                    if v>high[i,j]
                        high[i,j]=v
                        upper[i,j]=ticketword(ts)
                    end
                end
            end
        end
        for a=t:n-1
            prune && 1000*(y+suffix[a+1])<cutoff && break
            for j in ids[a+1]
                ticket=B.tickets[j]
                b=ticket.b+B.gap
                prune && 1000*(y+g[j]+suffix[b+1])<cutoff && continue
                push!(ts,ticket)
                visit(b,y+g[j])
                pop!(ts)
            end
        end
    end
    V>0 && visit(0,0)
    (;V,count,defined,low,high,lower,upper)
end
