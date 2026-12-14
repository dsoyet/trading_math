include("phase3.jl")
include("read3.jl")
ints62(s)=parse.(Int,split(s,':'))
function replay62(x,id)
    y=digits(id;base=5,pad=8).-2
    u=sum(abs,diff([0;y;0]))
    seg=UnitRange{Int}[]
    for t=1:8
        y[t]==0 && continue
        if t==1 || sign(y[t])!=sign(y[t-1])
            push!(seg,t:t)
        else
            seg[end]=first(seg[end]):t
        end
    end
    a=count(!iszero,y)
    n=length(seg)
    ok=trues(12)
    ok[1]=u<=8
    ok[5:9]=[all(length(r)>=2 for r in seg),all(length(r)<=3 for r in seg),n<=2,all(iseven,y),a<=4]
    v=10000
    d=0
    prop=trues(4)
    for j=0:2
        z=x[1+j:8+j]
        fees=abs.(diff([0;y;0]))
        eq=[200;cumsum(vec(vcat(-fees[1:8]',(4y.*z)'))).+200]
        push!(eq,eq[end]-fees[9])
        pk=accumulate(max,eq)
        d=max(d,maximum(pk-eq))
        ok[2] &= d<=16
        ok[3] &= all(25eq.>=23pk)
        ok[4] &= all(100abs(y[t])<=min(eq[2t],eq[2t+1]) for t=1:8)
        close=[eq[1:2:15];last(eq)]
        ok[10] &= all(close[3:end].>=close[1:end-2])
        highs=accumulate(max,close).==close
        ok[11] &= all(any(highs[t:t+2]) for t=2:7)
        v=min(v,last(eq)-200)
        total=0
        for r in seg
            gross=cumsum(4y[r].*z[r])
            net=last(gross)-sum(abs,diff([0;y[r];0]))
            ok[12] &= net>=-16
            total+=net
            j==1 || continue
            prop[2] &= y[first(r)]*x[first(r)]>0
            prop[3] &= allequal(y[r])
            prop[4] &= all(>(-12),gross[1:end-1])
            fifo=Int[]
            for t in r
                qty=abs(y[t])
                while length(fifo)>qty
                    popfirst!(fifo)
                end
                if length(fifo)<qty
                    prop[1] &= sum(fifo)>=0
                    append!(fifo,zeros(Int,qty-length(fifo)))
                end
                fifo .+= sign(y[t])*z[t]
            end
        end
        @assert last(eq)==200+total
    end
    (;v,mask=sum(2^(t-1)*ok[t] for t=1:12),prop,feat=[u,a,n,sum(y),d])
end
function check62()
    data62=rows3("E062.csv")
    fronts=rows3("E062-front.csv")
    @assert length(data62)==64*79
    inter=NamedTuple[]
    pf=NamedTuple[]
    for ((i,side),g) in groups3(t->(t.i,t.side),data62)
        group=1+(i>16)
        D=Dict(t.mask=>t for t in g)
        @assert length(D)==79
        x=ints62(D[0].path)
        cache=Dict{Int,Any}()
        replay(id)=get!(() -> replay62(x,id),cache,id)
        for t in g
            ids=ints62(t.ids)
            scores=ints62(t.scores)
            lo,hi=ints62(t.lo),ints62(t.hi)
            @assert t.v==scores[1]>=0 && t.count>=1 && all(lo.<=hi)
            @assert all(max(scores[j],scores[j+1])==t.v for j=2:2:8)
            for (j,id) in enumerate(ids)
                if id<0
                    @assert scores[j]==-10000
                    continue
                end
                b=replay(id)
                @assert b.v==scores[j] && b.mask&t.mask==t.mask
                @assert j==1 || b.prop[j÷2]==isodd(j)
                if b.v==t.v
                    @assert all(lo.<=b.feat.<=hi)
                end
            end
            count_ones(t.mask)==2 || continue
            a,b=findall(!iszero,digits(t.mask;base=2))
            A,B=D[2^(a-1)],D[2^(b-1)]
            @assert t.v<=min(A.v,B.v)<=max(A.v,B.v)<=D[0].v
            I=A.v+B.v-t.v-D[0].v
            sep(y)=any(ints62(y.lo).>hi) || any(ints62(y.hi).<lo)
            push!(inter,(;i,side,group,a,b,interaction=I,separate=Int(sep(A)&&sep(B)),bothcost=Int(max(A.v,B.v)<D[0].v)))
        end
        f=filter(t->t.i==i && t.side==side,fronts)
        @assert maximum(t.v for t in f)==D[0].v
        for t in f
            r=replay(t.id)
            @assert (r.feat[1],r.feat[5],r.v)==(t.u,t.d,t.v)
            @assert count(w->w.u<=t.u && w.d<=t.d && w.v>=t.v,f)==1
        end
        for h in (900,950,990,999,1000)
            D[0].v>0 || continue
            z=sort(filter(t->1000t.v>=h*D[0].v,f),by=t->(t.u,t.d))
            pts=filter(t->count(w->w.u<=t.u && w.d<=t.d,z)==1,z)
            for t in pts
                lower=maximum(((t.d-w.d)//(w.u-t.u) for w in pts if w.u>t.u);init=0//1)
                upper=minimum(((w.d-t.d)//(t.u-w.u) for w in pts if w.u<t.u);init=1//0)
                push!(pf,(;i,side,group,h,u=t.u,d=t.d,v=t.v,num=length(pts),supported=Int(lower<=upper)))
            end
        end
    end
    write3("summary062.csv",inter)
    write3("E062-pareto.csv",pf)
    for ((g,s),w) in groups3(t->(t.group,t.side),inter)
        println((g,s)," I ",[count(t->sign(t.interaction)==k,w) for k=-1:1]," split ",count(t->t.interaction==0 && t.separate==1,w)," both ",count(t->t.interaction==0 && t.separate*t.bothcost==1,w))
    end
    println("unsupported ",count(t->t.supported==0,pf)," of ",length(pf))
    println("multiple ",length(unique((t.i,t.side,t.h) for t in pf if t.num>1)))
end
check62()
