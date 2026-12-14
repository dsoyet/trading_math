include("E122.jl")
function exact123(q)
    x=repeat([0,6,-6],q)
    n=length(x)
    paths=Vector{Int}[]
    best=0
    function step(day,allowed,e,peak,curve)
        if day>n
            if e>best
                best=e
                empty!(paths)
            end
            e==best && push!(paths,curve)
            return
        end
        step(day+1,true,e,peak,[curve;peak-e])
        allowed || return
        for len=1:min(2,n-day+1)
            y=e-1
            top=peak
            dd=top-y
            c=copy(curve)
            for t=day:day+len-1
                y+=x[t]
                top=max(top,y)
                t==day+len-1 && (y-=1)
                dd=max(dd,top-y)
                push!(c,top-y)
            end
            dd<=2 && step(day+len,false,y,top,c)
        end
    end
    step(1,true,0,0,Int[])
    @assert best==4q && length(paths)==1<<q
    paths
end
function binary123(q,z)
    e=top=0
    drops=Int[]
    for j=0:q-1
        early=isodd(z>>j)
        early && (e-=1)
        push!(drops,top-e)
        !early && (e-=1)
        e+=6
        top=max(top,e)
        e-=1
        push!(drops,top-e,top-e)
    end
    drops
end
function balls123(q)
    n=1<<q
    words=[binary123(q,i) for i=0:n-1]
    if q<=6
        @assert Set(words)==Set(exact123(q))
    end
    v=zeros(Int,q+1)
    for i=0:n-1
        fill!(v,0)
        for j=0:n-1
            d=sum(abs(words[i+1][k]-words[j+1][k]) for k=1:3q)
            @assert d==count_ones(i⊻j)
            v[d+1]+=1
        end
        @assert v==[binomial(q,j) for j=0:q]
    end
    [(;q,n,r,size=sum(v[1:r+1]),enumerated=q<=6,status="EXACT") for r=0:q]
end
function refute123(M,h,r)
    n=size(M,1)
    # Each column is a target. Rows are all possible centers.
    hits=unique([findall(x->x<=r,M[i,:]) for i=1:n])
    cover=falses(length(hits),n)
    for (i,set) in enumerate(hits)
        cover[i,set].=true
    end
    order=sortperm(vec(sum(cover;dims=1)))
    nodes=0
    function solve(idx,budget)
        isempty(idx) && return true
        budget==0 && return false
        nodes+=1
        nodes>500000 && return false
        target=first(idx)
        uniquechoices=Set{Vector{Int}}()
        for i in axes(cover,1)
            cover[i,target] || continue
            left=[j for j in idx if !cover[i,j]]
            left in uniquechoices && continue
            push!(uniquechoices,left)
            solve(left,budget-1) && return true
            nodes>500000 && break
        end
        false
    end
    @assert !solve(order,h-1)
    nodes
end
function run123()
    write3("E123.csv",reduce(vcat,balls123(q) for q=1:10))
    rows=NamedTuple[]
    source=Dict((r.i,r.side,r.kind,r.D)=>r for r in rows3("E083.csv") if r.L==2 && r.H==3 && r.D>0 && r.g==1)
    for (key,zs) in groups3(z->(z.i,z.side,z.kind,z.D),rows3("E122.csv"))
        words,curves=near122(source[key])
        ids=Dict(w=>i for (i,w) in enumerate(words))
        M=distances122(curves)
        for z in zs
            chosen=[ids[w] for w in split(z.reps,';')]
            @assert length(chosen)==z.hi==z.lo
            r=UNIT122÷z.den
            m=M[z.layer]
            @assert all(i->any(j->m[j,i]<=r,chosen),eachindex(words))
            nodes=refute123(m,z.hi,r)
            push!(rows,(;z.i,z.side,z.kind,z.D,z.layer,z.den,z.hi,nodes,status=nodes>500000 ? "NODE_LIMIT" : "EXACT"))
        end
    end
    println((length(rows),maximum(t.nodes for t in rows)))
    write3("E123-check.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run123()
