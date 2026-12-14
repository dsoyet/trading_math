include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
const modes109=(:none,:entry,:exit,:net,:drop,:full)
const P109=200 .+ [0,0,0,3,6,4,4,4,7,7,7]
function episode109(p,a,b,side,i,j,L)
    start=a+2+i
    stop=b+2+j
    z=-1
    minz=-1
    top=0
    req=typemin(Int)
    fix=percent=0
    for k=start:stop
        z=2side*(p[k]-p[start])-1
        req=max(req,L==0 ? typemin(Int) : cld(2p[k],L)-z)
        top=max(top,z)
        minz=min(minz,z)
        fix=min(fix,z-top)
        percent=min(percent,10z-9top)
    end
    z-=1
    (;i,j,z,d=top-z,u=min(minz,z),req,fix=min(fix,z-top),percent=min(percent,10z-9top))
end
function label109(w,mode)
    mode==:none ? 0 : mode==:entry ? w.i : mode==:exit ? w.j : mode==:net ? w.z :
    mode==:drop ? w.d : 3w.i+w.j
end
function graph109(p,kind,L,lo,hi,gap)
    n=length(p)-3
    graph=[NamedTuple[] for t=0:n]
    for a=0:n,b=a+lo:min(a+hi,n),side in (-1,1)
        w=[episode109(p,a,b,side,i,j,L) for (i,j) in timing(1,kind)]
        push!(graph[a+1],(;a,b,side,after=min(n,b+gap),w))
    end
    graph
end
function adapt109(graph,D,mode;initial=40,amount=5)
    n=length(graph)-1
    memo=Dict{NTuple{3,Int},Int}()
    function step(t,e,s)
        t>=n && return e
        key=(t,e,s)
        haskey(memo,key) && return memo[key]
        best=step(t+1,e,s)
        for edge in graph[t+1]
            any(w->w.req>e || (D!=0 && (s+10w.u<0 || (D==1 ? w.fix< -amount : e+w.percent<0))),edge.w) && continue
            states=Dict{Int,Tuple{Int,Int}}()
            for w in edge.w
                k=label109(w,mode)
                r=e+w.z
                d=D==0 ? 0 : min(s+10w.z,D==1 ? 10amount-10w.d : r-9w.d)
                x,y=get(states,k,(r,d))
                states[k]=(min(r,x),min(d,y))
            end
            val=minimum(step(edge.after,x,y) for (x,y) in values(states))
            best=max(best,val)
        end
        memo[key]=best
        best
    end
    result=step(0,initial,D==0 ? 0 : D==1 ? 10amount : initial)
    result-initial,length(memo)
end
function brute109(kind,L,D,mode)
    function play(a,side,i,j,e,peak)
        init=e
        localpeak=e
        e-=1
        for k=a+2+i:a+5+j+1
            first=a+2+i
            if k==a+5+j+1
                e-=1
            else
                k==first || (e+=2side*(P109[k]-P109[k-1]))
                L>0 && L*e<2P109[k] && return nothing
            end
            peak=max(peak,e)
            localpeak=max(localpeak,e)
            D==1 && peak-e>5 && return nothing
            D==2 && 10e<9peak && return nothing
        end
        (;i,j,e,peak,z=e-init,d=localpeak-e)
    end
    best=40
    for a=0:5,side in (-1,1)
        xs=[play(a,side,i,j,40,40) for (i,j) in timing(1,kind)]
        any(isnothing,xs) && continue
        value=typemax(Int)
        for (_,group) in groups3(w->label109(w,mode),xs)
            r=minimum(w.e for w in group)
            if a==0
                for s in (-1,1)
                    ys=[play(5,s,i,j,w.e,w.peak) for w in group for (i,j) in timing(1,kind)]
                    any(isnothing,ys) || (r=max(r,minimum(w.e for w in ys)))
                end
            end
            value=min(value,r)
        end
        best=max(best,value)
    end
    best-40
end
function run109()
    rows=NamedTuple[]
    for kind in (:joint,:independent),L in (0,11),D=0:2
        graph=graph109(P109,kind,L,3,3,2)
        vals=Int[]
        for mode in modes109
            v,states=adapt109(graph,D,mode)
            @assert v==brute109(kind,L,D,mode)
            push!(vals,v)
            push!(rows,(;kind,L,D,mode,lower=v,upper=v,states,status="EXACT"))
        end
        println((kind,L,D,vals))
    end
    write3("E109.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run109()
