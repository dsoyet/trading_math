include("E118.jl")
const A121=[(0,6,-1)]
const B121=[(1,9,-1)]
const F121=[(0,8,-1)]
function tight121(x)
    out=NamedTuple[]
    for (u,v,kind,p,q) in ((A121,B121,:L,2,-2),(A121,B121,:D,-1,1),(A121,F121,:L,2,2),(F121,B121,:D,1,1))
        found=false
        for i=-1:1,j=-1:1
            a,h=play117(x,u,(i,),(1,))
            b,g=play117(x,v,(j,),(1,))
            for t=1:length(a),s=1:t
                if kind==:L
                    s==t && h[t]==g[t]==1 && -3-a[t]==p && -3-b[t]==q || continue
                else
                    a[s]-a[t]-6==p && b[s]-b[t]-6==q || continue
                end
                push!(out,(;kind,p,q,i,j,s,t,first=word117(u),second=word117(v)))
                found=true
                break
            end
            found && break
        end
        @assert found
    end
    write3("E121-events.csv",out)
end
function other121(x)
    st=[state117(x,p) for p in all117()]
    best=0//1
    for u in st,v in st
        u.gain==v.gain==8 && continue
        r=window118(u.cost,v.cost)
        isnothing(r) && continue
        best=max(best,maximum(t*u.gain+(1-t)*v.gain for t in r))
    end
    @assert best==102//13
    a=state117(x,[(2,9,-1)])
    b=state117(x,A121)
    @assert maximum(a.cost+3b.cost .- 200)==-2
    @assert (a.gain+25b.gain)//26==best
end
function feasible121(x,u,v,l,d,k,w)
    for i=-1:1,j=-1:1
        a,h=play117(x,u,(i,),(w,))
        b,g=play117(x,v,(j,),(k-w,))
        e=50k .+ a .+ b
        any(e .< (47-l).*(h.+g)) && return false
        maximum(accumulate(max,e).-e)>k*(6+d) && return false
    end
    true
end
function case121(x,l,d,k)
    valid=Int[]
    for w=0:k
        ok=feasible121(x,A121,B121,l,d,k,w)
        @assert ok==(1//2-d/2<=w//k<=1//2+l/4)
        @assert !feasible121(x,A121,F121,l,d,k,w)
        @assert !feasible121(x,F121,B121,l,d,k,w)
        ok && push!(valid,w)
    end
    lo,hi=isempty(valid) ? (-1,-1) : extrema(valid)
    (;l,d,k,lo,hi,count=length(valid),status="EXACT")
end
function run121()
    x=d051(171131)
    tight121(x)
    other121(x)
    rows=[case121(x,i//4,j//4,k) for i=-3:3 for j=-3:3 for k=1:16]
    for k=3:2:31
        below=case121(x,1//(k+1),1//(k+1),k)
        at=case121(x,1//k,1//k,k)
        @assert below.count==0 && at.count==1
        push!(rows,below,at)
    end
    println(length(rows))
    write3("E121.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run121()
