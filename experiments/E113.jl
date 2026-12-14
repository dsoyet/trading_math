include("E078.jl")
function observations113(x,kind)
    n=length(x)-2
    p=cumsum([200-x[1];x])
    function observe(a,b,side,i,j)
        path=[0; 2side .* (p[a+2+i:b+2+j].-p[a+2+i]).-1]
        push!(path,last(path)-1)
        peak=accumulate(max,path)
        need=maximum(cld(47p[a+2+i+k],200)-path[k+2] for k=0:b+j-a-i)
        (;i,j,l=last(path),d=last(peak)-last(path),u=minimum(path),fix=maximum(peak.-path),
          pc=maximum(9peak.-10path),constant=47-minimum(path[2:end-1]),floating=need)
    end
    G=[NamedTuple[] for _=0:n]
    for a=0:n,b=a+3:n,s in (-1,1)
        w=[observe(a,b,s,i,j) for (i,j) in timing(1,kind)]
        g=minimum(z.l for z in w)
        g>0 || continue
        push!(G[a+1],(;b,s,w,g,len=b-a))
    end
    G
end
function solve113(G,kind,L,D,g,H,mode)
    n=length(G)-1
    spread=kind==:joint ? 0 : 2
    memo=Dict{NTuple{3,Int},Int}()
    function step(t,e,r)
        t+3>n && return e
        key=(t,e,r)
        haskey(memo,key) && return memo[key]
        v=step(t+1,e,r)
        for z in G[t+1]
            H&1!=0 && z.len-spread<4 && continue
            H&2!=0 && z.len+spread>9 && continue
            any(o->(L==1 && e<o.constant) || (L==2 && e<o.floating) ||
                (D!=0 && (r+10o.u<0 || (D==1 ? o.fix>5 : e<o.pc))),z.w) && continue
            states=Dict{Int,Tuple{Int,Int}}()
            for (ix,w) in enumerate(z.w)
                id=mode==:none ? 0 : mode==:entry ? w.i : mode==:late ? Int(w.j==1) : ix
                y=e+w.l
                h=D==0 ? 50 : min(r+10w.l,D==1 ? 50-10w.d : y-9w.d)
                i,j=get(states,id,(y,h))
                states[id]=(min(i,y),min(j,h))
            end
            score=minimum(step(z.b+2+2g,i,j) for (i,j) in values(states))
            v=max(v,score)
        end
        memo[key]=v
    end
    step(0,50,50)-50
end
function run113()
    rows=NamedTuple[]
    a=rows3("E080.csv")
    for (_,zs) in groups3(t->(t.i,t.side,t.kind),a)
        z=first(zs)
        kind=Symbol(z.kind)
        G=observations113(d050(z.i,z.side),kind)
        for r in zs
            L=r.mask&1
            D=(r.mask&2)==0 ? 0 : 1+r.pct
            g=(r.mask>>2)&1
            H=r.mask&8==0 ? 0 : 3
            none,entry,late,full=[solve113(G,kind,L,D,g,H,m) for m in (:none,:entry,:late,:full)]
            @assert none==r.lower==r.upper && none<=late<=full
            @assert kind==:joint ? entry==full : entry==none && late==full
            @assert (D!=0 || none==full) && (none==0)==(full==0)
            push!(rows,(;r.i,r.side,r.kind,r.pct,r.mask,none,entry,late,full,status="EXACT"))
        end
    end
    for (k,z) in groups3(r->(r.kind,r.pct),rows)
        println((k,count(r->r.full>r.none,z),count(r->20r.none<19r.full,z),maximum(r.full-r.none for r in z)))
    end
    write3("E113.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run113()
