include("E117.jl")
function plans119(kind)
    len=kind==:joint ? (4:9) : (6:7)
    a=[(i,i+l,s) for l in len for i=0:16-l for s in (-1,1)]
    p=[NTuple{3,Int}[]]
    append!(p,[[t] for t in a])
    append!(p,[[u,v] for u in a for v in a if u[2]+4<=v[1]])
    p
end
function paths119(x,p,kind)
    histories=Tuple{Vector{Int},Vector{Int}}[]
    for shifts in Iterators.product(fill(timing(1,kind),length(p))...)
        e=[50]
        h=[0]
        cash=50
        held=0
        for t=-1:17
            t>=0 && (cash+=2x[t+1]*held)
            push!(e,cash)
            push!(h,abs(held))
            for act in (2,1)
                for (k,ticket) in enumerate(p)
                    ticket[act]+shifts[k][act]==t || continue
                    cash-=1
                    held=act==1 ? ticket[3] : 0
                end
                push!(e,cash)
                push!(h,abs(held))
            end
        end
        @assert held==0
        push!(histories,(e,h))
    end
    histories
end
function constraints119(histories,pct)
    n=58
    m=fill(typemax(Int),n+n*(n+1)÷2)
    gain=typemax(Int)
    for (e,h) in histories
        @assert length(e)==n
        gain=min(gain,e[end]-50)
        for i=1:n
            m[i]=min(m[i],e[i]-47h[i])
        end
        k=n
        for j=1:n,i=1:j
            k+=1
            m[k]=min(m[k],pct==0 ? 5+e[j]-e[i] : 10e[j]-9e[i])
        end
    end
    u=[minimum(@view m[1:n]),minimum(@view m[n+1:end])]
    (;gain,m,bad=findall(<(0),m),u,fail=findall(<(0),u))
end
function interval119(a,b,ix,iy)
    # fraction of first bounded above by its violations and below by second's
    lo=0//1
    hi=1//1
    for i in ix
        b[i]<0 && return nothing
        hi=min(hi,b[i]//(b[i]-a[i]))
    end
    for i in iy
        lo=max(lo,-b[i]//(a[i]-b[i]))
        lo>hi && return nothing
    end
    lo,hi
end
function verify119(histories,pct,sol)
    (v,i,j,t)=sol
    w=Int(numerator(t))
    k=Int(denominator(t))
    gain=typemax(Int)
    for (a,q) in histories[i],(b,r) in histories[j]
        e=w*a+(k-w)*b
        h=w*q+(k-w)*r
        @assert all(e .>=47h)
        peak=accumulate(max,e)
        @assert pct==0 ? maximum(peak.-e)<=5k : all(10e .>= 9peak)
        gain=min(gain,last(e)-50k)
    end
    @assert gain==k*v
end
function case119(i,side,kind,pct,plans,hist,baseline)
    states=[constraints119(h,pct) for h in hist]
    whole=maximum(z.gain for z in states if isempty(z.bad))
    @assert whole==baseline
    single=coarse=full=dense=(0//1,1,1,0//1)
    order=sortperm(states;by=z->z.gain,rev=true)
    for j in order
        a=states[j]
        for l in order
            b=states[l]
            b.gain>a.gain && continue
            a.gain<=min(coarse[1],dense[1],single[1]) && break
            z=interval119(a.m,b.m,a.bad,b.bad)
            isnothing(z) && continue
            lo,hi=z
            score=hi*a.gain+(1-hi)*b.gain
            if score>full[1]
                full=(score,j,l,hi)
            end
            if score>dense[1] && (hi>lo || denominator(hi)==1)
                dense=(score,j,l,hi)
            end
            if score>single[1] && (l==1 || j==1)
                single=(score,j,l,hi)
            end
            if score>coarse[1]
                r=interval119(a.u,b.u,a.fail,b.fail)
                isnothing(r) && continue
                t=r[2]
                v=t*a.gain+(1-t)*b.gain
                v>coarse[1] && (coarse=(v,j,l,t))
            end
        end
    end
    for sol in (single,coarse,full,dense)
        verify119(hist,pct,sol)
    end
    u,c,v,d=first.((single,coarse,full,dense))
    @assert whole<=u<=d<=v && c<=v && (u==0)==(v==0)
    (;i,side,kind,pct,whole,scaled=u,coarse=c,regular=d,full=v,weight=full[4],
        first=word117(plans[full[2]]),second=word117(plans[full[3]]),status="EXACT")
end
function run119(;audit=false)
    file="E119.csv"
    path=joinpath(phase3,file)
    baseline=Dict((r.i,r.side,Symbol(r.kind),r.pct)=>r.lower for r in rows3("E080.csv") if r.mask==15)
    rows=NamedTuple[]
    for i=1:64,side in (-1,1),kind in (:joint,:independent)
        !audit && now()>=limit3 && return
        !audit && seen3(path,"$i,$side,$kind,1") && continue
        plans=plans119(kind)
        x=d050(i,side)
        hist=[paths119(x,p,kind) for p in plans]
        part=[case119(i,side,kind,pct,plans,hist,baseline[(i,side,kind,pct)]) for pct=0:1]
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
        if side==1 && kind==:independent && i%8==0
            println(i)
            flush(stdout)
        end
    end
    audit && write3(file,rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run119()
