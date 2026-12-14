include("E083.jl")
const UNIT122=4800*64
function curve122(x,kind,D,plan)
    cumulative=zeros(Int,5)
    features=zeros(Int,6,64)
    e=r=50
    next=0
    for w in plan
        t=w.t
        for k=t.a:t.b-1
            y=x[k+2]*t.side
            features[1,k+1]=t.side==1 ? 75 : 0
            features[2,k+1]=t.side== -1 ? 75 : 0
            features[3,k+1]=k==t.a ? 600 : 0
            features[4,k+1]=25max(0,y)
            features[5,k+1]=25max(0,-y)
        end
        a=t.a-1
        b=t.b+1
        for k=next:min(63,a-1)
            features[6,k+1]=96min(50,r)
        end
        profile=fill(50,b-a+1)
        for (i,j) in timing(1,kind)
            z=top=0
            for k=a:b
                if k==t.a+i
                    z-=1
                elseif t.a+i<k<=t.b+j
                    z+=2x[k+1]*t.side
                    top=max(top,z)
                    k==t.b+j && (z-=1)
                end
                left=min(r+10z,D==1 ? 50+10(z-top) : e+10z-9top)
                profile[k-a+1]=min(profile[k-a+1],left)
            end
        end
        for k=max(0,a):min(63,b)
            features[6,k+1]=96profile[k-a+1]
        end
        r=advance83(w,e,r,2,D)
        @assert min(r,50)==last(profile)
        e+=w.l
        next=b+1
    end
    for k=next:63
        features[6,k+1]=96min(50,r)
    end
    for k=1:64,l=1:5
        cumulative[l]+=features[l,k]
        features[l,k]=cumulative[l]
    end
    @assert all(x->0<=x<=4800,features)
    features
end
function direct122(x,kind,D,plan)
    low=fill(50,64)
    for shifts in Iterators.product(fill(timing(1,kind),length(plan))...)
        e=peak=50
        held=0
        for k=-1:63
            k>=0 && (e+=2held*x[k+1])
            peak=max(peak,e)
            for (j,w) in enumerate(plan)
                a,b=shifts[j]
                if k==w.t.b+b
                    held=0
                    e-=1
                end
                if k==w.t.a+a
                    held=w.t.side
                    e-=1
                end
            end
            r=D==1 ? 50+10(e-peak) : 10*e-9peak
            k>=0 && (low[k+1]=min(low[k+1],r))
        end
    end
    96low
end
function near122(z)
    kind=Symbol(z.kind)
    x=d053(z.i,z.side)
    net=setup83(edges83(x,kind),kind,z.g,z.H)
    goal=50+cld(19z.lower,20)
    plan=Edge83[]
    words=String[]
    curves=Matrix{Int}[]
    stats=NTuple{4,Int}[]
    function visit(t,e,r,d,m,occ)
        if e>=goal
            push!(words,join((string(w.t.a,":",w.t.b,":",w.t.side) for w in plan),"|"))
            f=curve122(x,kind,z.D,plan)
            if length(plan)<=2 || (isempty(curves) && length(plan)<=4)
                @assert direct122(x,kind,z.D,plan)==f[6,:]
            end
            push!(curves,f)
            push!(stats,(length(plan),occ,m,e-50))
        end
        for a=t:61
            e+net.ub[a+1]>=goal || break
            for w in net.adj[a+1]
                j=min(64,w.t.b+net.gap)
                y=e+w.l
                y+net.ub[j+1]>=goal || continue
                R=advance83(w,e,r,2,z.D)
                R<0 && continue
                push!(plan,w)
                visit(j,y,R,max(d-w.l,w.tail),max(m,d-w.u,w.drop),occ+w.t.b-a)
                pop!(plan)
            end
        end
    end
    visit(0,50,50,0,0,0)
    @assert length(unique(words))==length(curves)==z.count
    @assert [extrema(s[k] for s in stats) for k=1:3]==[(z.minN,z.maxN),(z.minA,z.maxA),(z.minDD,z.maxDD)]
    @assert maximum(s[4] for s in stats)==z.lower
    words,curves
end
function distances122(curves)
    c=length(curves)
    A=zeros(Int,c,c)
    B=similar(A)
    for i=1:c,j=1:i
        for l=1:6
            d=sum(abs(curves[i][l,t]-curves[j][l,t]) for t=1:64)
            if l==6
                B[i,j]=B[j,i]=max(A[i,j],d)
            else
                A[i,j]=A[j,i]=max(A[i,j],d)
            end
        end
    end
    A,B
end
function cover122(M,radius;limit=200000)
    n=size(M,1)
    sets=[BitSet(findall(<=(radius),M[:,i])) for i in 1:n]
    # Remove a center only if a retained alternative covers its entire set.
    centers=BitSet()
    for i in sortperm(length.(sets);rev=true)
        any(j->issubset(sets[i],sets[j]),centers) || push!(centers,i)
    end
    best=Int[]
    left=BitSet(1:n)
    while !isempty(left)
        j=argmax(i->length(intersect(sets[i],left)),centers)
        push!(best,j)
        setdiff!(left,sets[j])
    end
    nodes=0
    bound=1
    partial=Int[]
    function branch(remain,available)
        if isempty(remain)
            length(partial)<length(best) && (best=copy(partial))
            return
        end
        length(partial)+1>=length(best) && return
        nodes+=1
        opts=[intersect(sets[i],available) for i in remain]
        sort!(opts;by=length)
        isempty(first(opts)) && return
        used=BitSet()
        lb=0
        for u in opts
            if isdisjoint(u,used)
                union!(used,u)
                lb+=1
            end
        end
        isempty(partial) && (bound=lb)
        lb+length(partial)>=length(best) && return
        rest=copy(available)
        for j in sort(collect(first(opts));by=i->length(intersect(sets[i],remain)),rev=true)
            nodes>=limit && break
            push!(partial,j)
            delete!(rest,j)
            branch(setdiff(remain,sets[j]),rest)
            pop!(partial)
        end
    end
    branch(BitSet(1:n),centers)
    @assert all(i->minimum(M[i,j] for j in best)<=radius,1:n)
    upper=length(best)
    lower=nodes<limit ? upper : bound
    @assert 1<=lower<=upper
    lower,upper,best,nodes
end
function case122(z)
    words,curves=near122(z)
    rows=NamedTuple[]
    for (layer,M) in enumerate(distances122(curves)),den in (16,8)
        radius=UNIT122÷den
        lo,hi,ids,nodes=cover122(M,radius)
        if z.count<=12
            opt=minimum(count_ones(u) for u=1:(1<<z.count)-1 if
                all(i->any(j->isodd(u>>(j-1)) && M[i,j]<=radius,1:z.count),1:z.count))
            @assert lo==hi==opt
        end
        center=minimum(maximum(M;dims=2))
        @assert (center<=radius)==(hi==1)
        reps=join(words[ids],";")
        push!(rows,(;z.i,z.side,z.kind,z.D,layer,den,z.lower,z.count,unit=UNIT122,diameter=maximum(M),center,lo,hi,nodes,reps,status=lo==hi ? "EXACT" : "NODE_LIMIT"))
    end
    rows
end
function run122(;audit=false)
    path=joinpath(phase3,"E122.csv")
    rows=NamedTuple[]
    for z in rows3("E083.csv")
        z.g==1 && z.H==3 && z.L==2 && z.D>0 && z.lower>0 || continue
        !audit && now()>=limit3 && return
        !audit && seen3(path,"$(z.i),$(z.side),$(z.kind),$(z.D),2,8") && continue
        part=case122(z)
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
        if z.count>150
            println((z.i,z.side,z.kind,z.D,z.count,[t.hi for t in part]))
            flush(stdout)
        end
    end
    audit && write3("E122.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run122()
