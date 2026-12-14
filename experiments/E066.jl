include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketrange.jl")
function plan66(x,B)
    ts=B.tickets
    P=cumsum([0;x])
    gains=[[o.side*(P[o.b+j]-P[o.a+j]) for j=1:3] for o in ts]
    records=NamedTuple[]
    ids=Int[]
    function step(a)
        k=length(ids)
        tickets=ts[ids]
        net=sum(o->o.side*(o.b-o.a),tickets;init=0)
        active=sum(o->o.b-o.a,tickets;init=0)
        code=k==0 ? 0 : 1+4*(sign(net)+1)+2*(active>=6)+(k>1)
        score=ntuple(3) do bias
            base=-9k
            slope=0
            for i in ids
                g=gains[i]
                risky=bias==1 || (bias==2 ? ts[i].side<0 : ts[i].side>0)
                base+=(risky ? 1 : 3)*sum(g)
                slope+=risky ? 2sum(g)-6maximum(g) : 0
            end
            (base,slope)
        end
        if k==0
            props=(1,1,1,1,1,2,2,2,2)
        else
            _,_,_,_,win,pay,con,loss,diff,entry,trend=ticketstat(x,1,tickets)
            props=Int.((trend==1,entry==1,all(o->o.side*x[o.a+1]<0,tickets),k<=2,loss<3//2,
                ismissing(diff) ? 2 : diff>0,ismissing(pay) ? 2 : pay>=2,win>=3//5,ismissing(con) ? 2 : con>=4//5))
        end
        push!(records,(;net,active,k,code,score,props,word=k==0 ? "empty" : ticketword(tickets)))
        for (i,t) in enumerate(ts)
            t.a<a && continue
            push!(ids,i)
            step(t.b+B.gap)
            pop!(ids)
        end
    end
    step(0)
    records
end
function envelope66(r,b)
    lines=Dict{Int,Int}()
    for y in r
        a,s=y.score[b]
        lines[s]=max(get(lines,s,-100000),a)
    end
    cuts=Set([0//1,1//1])
    for (s,a) in lines
        l=maximum(((z-a)//(s-d) for (d,z) in lines if d<s);init=0//1)
        u=minimum(((a-z)//(d-s) for (d,z) in lines if d>s);init=1//1)
        l<=u && push!(cuts,l,u)
    end
    sort(collect(cuts))
end
function run66()
    out=NamedTuple[]
    checks=NamedTuple[]
    for i=1:32,side in (-1,1)
        now()<limit3 || return
        z=randn(Xoshiro(4310000+i),14)
        for t=2:14
            z[t]=.6z[t-1]+.8z[t]
        end
        x=round.(Int,8z)
        x[2:2:end].*=side
        B=ticketbook(x,1,timing(1,:joint),.5)
        r=plan66(x,B)
        for bias=1:3
            cuts=envelope66(r,bias)
            for j=1:2length(cuts)-1
                l,u=cuts[(j+1)÷2],cuts[(j+2)÷2]
                t=(l+u)//2
                w=[a*denominator(t)+s*numerator(t) for (a,s) in (y.score[bias] for y in r)]
                v=maximum(w)
                # independent prefix DP on conditional expectation
                f=zeros(Int,13)
                for b=1:12
                    f[b+1]=f[b]
                    for o in B.tickets
                        o.b==b || continue
                        g=[o.side*sum(x[o.a+j:o.b+j-1]) for j=1:3]
                        p=(bias==1 || (bias==2 ? o.side<0 : o.side>0)) ? 1//3 : 0//1
                        worst=findfirst(==(maximum(g)),g)
                        expected=sum(g[h]*(1-2*((1-t)*p+t*(h==worst)*3p)) for h=1:3)/3-1
                        f[b+1]=max(f[b+1],f[max(0,o.a-2)+1]+Int(9denominator(t)*expected))
                    end
                end
                @assert v==last(f)
                endpoint=t==0 || t==1
                if endpoint
                    for a=1:9
                        val=ntuple(g->maximum((w[k] for k in eachindex(r) if r[k].props[a]==g-1);init=-100000),3)
                        @assert maximum(val)==v
                        push!(checks,(;i,side,bias,t=Int(t),a,v,no=val[1],yes=val[2],na=val[3]))
                    end
                end
                for h in (endpoint && v>0 ? (900,950,990,999,1000) : (1000,))
                    ids=findall(y->1000y>=h*v,w)
                    mask=foldl(|,(1<<r[a].code for a in ids))
                    bounds(p)=join(extrema(getproperty(r[a],p) for a in ids),':')
                    push!(out,(;i,side,bias,l,u,t,V=v//denominator(t),h,count=length(ids),mask,net=bounds(:net),active=bounds(:active),trades=bounds(:k),witness=r[findmax(w)[2]].word))
                end
            end
        end
    end
    write3("E066.csv",out)
    write3("E066-props.csv",checks)
end
run66()
