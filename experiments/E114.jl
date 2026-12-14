include("E113.jl")
module Family114
include("E083.jl")
end
struct Choice114
    b::Int
    len::Int
    fixed::Int
    floating::Int
    req::Int
    loss::Int
    pct::Int
    options::Vector{Vector{NTuple{3,Int}}}
end
function pack114(z,mode)
    a=Dict{Int,NTuple{3,Int}}()
    for (i,w) in enumerate(z.w)
        id=mode==:full ? i : mode==:none ? 0 : Int(w.j==mode)
        v=(w.l,-10w.d,w.l-9w.d)
        a[id]=min.(get(a,id,v),v)
    end
    candidates=sort(unique(collect(values(a))))
    [x for x in candidates if !any(y->y!=x && all(y.<=x),candidates)]
end
function graph114(G,kind)
    A=[Choice114[] for _ in G]
    modes=kind==:joint ? (:none,1,:full,0,-1) : (:none,1,:full)
    for i in eachindex(G),z in G[i]
        w=z.w
        push!(A[i],Choice114(z.b,z.len,maximum(x.constant for x in w),
            maximum(x.floating for x in w),-10minimum(x.u for x in w),
            maximum(x.fix for x in w),maximum(x.pc for x in w),
            [pack114(z,m) for m in modes]))
    end
    A
end
function solve114(A,kind,L,D,g,H,mode)
    n=length(A)-1
    spread=kind==:joint ? 0 : 2
    memo=Dict{NTuple{3,Int},Int}()
    function step(t::Int,e::Int,r::Int)::Int
        t+3>n && return e
        key=(t,e,r)
        old=get(memo,key,-1)
        old>=0 && return old
        v=step(t+1,e,r)
        for z in A[t+1]
            H&1!=0 && z.len-spread<4 && continue
            H&2!=0 && z.len+spread>9 && continue
            L==1 && e<z.fixed && continue
            L==2 && e<z.floating && continue
            D!=0 && (r<z.req || (D==1 ? z.loss>5 : e<z.pct)) && continue
            for k in (mode==4 ? (2,4,5) : (mode,))
                score=typemax(Int)
                for (l,u,h) in z.options[k]
                    next=D==0 ? 50 : min(r+10l,D==1 ? 50+u : e+h)
                    score=min(score,step(z.b+2+2g,e+l,next))
                    score<=v && break
                end
                v=max(v,score)
            end
        end
        memo[key]=v
    end
    step(0,50,50)-50
end
function small114()
    for (_,zs) in groups3(t->(t.i,t.side,t.kind),rows3("E113.csv"))
        z=first(zs)
        kind=Symbol(z.kind)
        G=graph114(observations113(d050(z.i,z.side),kind),kind)
        for r in zs
            L=r.mask&1
            D=(r.mask&2)==0 ? 0 : 1+r.pct
            g=(r.mask>>2)&1
            H=r.mask&8==0 ? 0 : 3
            @assert ntuple(m->solve114(G,kind,L,D,g,H,m),3)==(r.none,r.late,r.full)
        end
    end
    println("E113 matched")
end
function case114(zs)
    z=first(zs)
    kind=Symbol(z.kind)
    G=graph114(observations113(Family114.d053(z.i,z.side),kind),kind)
    rows=NamedTuple[]
    for r in zs
        solve(m)=solve114(G,kind,r.L,r.D,r.g,r.H,m)
        none,late,full=ntuple(solve,3)
        bit=kind==:joint && late<full ? solve(4) : late
        @assert none==r.lower==r.upper && none<=late<=bit<=full
        @assert kind==:joint || late==full
        @assert (r.D!=0 || none==full) && (none==0)==(full==0)
        push!(rows,(;r.i,r.side,r.kind,r.g,r.H,r.L,r.D,none,late,bit,full,status="EXACT"))
    end
    @assert length(rows)==72
    rows
end
function run114()
    path=joinpath(phase3,"E114.csv")
    small114()
    for ((i,side,kind),zs) in groups3(t->(t.i,t.side,t.kind),rows3("E083.csv"))
        now()<limit3 || return
        seen3(path,"$i,$side,$kind,1,3,2,2") && continue
        rows=case114(zs)
        atomic(path) do io
            isfile(path) ? write(io,read(path)) : println(io,join(keys(first(rows)),','))
            for z in rows
                println(io,join(values(z),','))
            end
        end
        println((i,side,kind,count(z->z.none<z.full,rows)))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run114()
