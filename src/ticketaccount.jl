# T92, units of 1/2 for balances and 1/20 for reserve. Entry and exit each cost 1/2.
function accountbook(x,kind)
    E=timing(1,kind)
    B=ticketbook(x,1,E,.5)
    function events(t)
        l=u=h=f=amount=tail=hold=0
        l=f=tail=hold=typemax(Int)
        for (i,j) in E
            b=-1
            peak=0
            first=t.a+2+i
            last=t.b+1+j
            for a=first-1:last+1
                if a==last+1
                    b-=1
                elseif a>=first
                    b+=2t.side*x[a]
                end
                peak=max(peak,b)
                a<=last && (hold=min(hold,b))
                u=min(u,b)
                h=min(h,10b-9peak)
                amount=min(amount,10(b-peak))
            end
            l=min(l,b)
            f=min(f,10b-9peak)
            tail=min(tail,10(b-peak))
        end
        @assert l==2t.low
        (;t,l,u,h,f,amount,tail,hold)
    end
    (;B,items=events.(B.tickets))
end
function accountvalue(book,mode,cap;one=false,minimumheld=40)
    (;B,items)=book
    @assert mode in 0:3
    levels=[[(50,50,0,0)] for _=0:B.n]
    at=1
    width=1
    for t=1:B.n
        z=copy(levels[t])
        while at<=length(items) && items[at].t.b==t
            w=items[at]
            id=at
            at+=1
            w.l>0 && t-w.t.a<=cap || continue
            for (ix,(e,s,_,_)) in enumerate(levels[max(0,w.t.a-B.gap)+1])
                mode==3 && e+w.hold<minimumheld && continue
                b=mode==1 ? 50 : e
                a=mode==1 ? w.amount : w.h
                f=mode==1 ? w.tail : w.f
                mode!=0 && min(s+10w.u,b+a)<0 && continue
                push!(z,(e+w.l,mode==0 ? 50 : min(s+10w.l,b+f),id,ix))
            end
        end
        sort!(z;rev=true)
        top=-1
        empty!(levels[t+1])
        for r in z
            r[2]>top || continue
            push!(levels[t+1],r)
            top=r[2]
            one && break
        end
        width=max(width,length(levels[t+1]))
    end
    chosen=Ticket[]
    idx=last(levels)[1]
    best=idx[1]-50
    while idx[3]>0
        o=items[idx[3]].t
        push!(chosen,o)
        idx=levels[max(0,o.a-B.gap)+1][idx[4]]
    end
    reverse!(chosen)
    @assert 2sum(t->t.low,chosen;init=0.)==best
    (;best,width,chosen)
end
