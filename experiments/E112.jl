include("E109.jl")
function d073(N,n)
    block=200 .+ [repeat([0,-1,0,2,N+3,N+1],N);0;0;0;2;2;2;6]
    [block[mod1(i,length(block))] for i=1:n+3]
end
function rules112(N,kind)
    P=6N+7
    paths=d073(N,P+2)
    graph=graph109(paths,kind,0,3,3,2)
    edges=[NamedTuple[] for a=1:P]
    for a=0:P-1,z in graph[a+1]
        w=z.w
        good=minimum(x.z for x in w)>0 && minimum(x.fix for x in w)>=-6
        isA=a<6N && a%6==0
        isC=a==6N || (kind==:joint && a==6N+1)
        @assert good==((isA || isC) && z.side==1) (a,z.side,kind,good)
        good || continue
        @assert minimum(x.z for x in w)==2
        @assert (6+minimum(x.u for x in w),maximum(x.d for x in w))==(isA ? (3,5) : (5,1))
        for d=0:6
            all(x->d-x.u<=6,w) || continue
            push!(edges[a+1],(;d,w))
        end
    end
    edges
end
function solve112(E,N,n,mode)
    f=zeros(Int,n+1,7)
    for t=n-1:-1:0
        for d=0:6
            f[t+1,d+1]=f[t+2,d+1]
        end
        t+3>n && continue
        for edge in E[mod1(t+1,length(E))]
            d=edge.d
            g=Dict{Int,Tuple{Int,Int}}()
            for (i,x) in enumerate(edge.w)
                k=mode==:none ? 0 : mode==:full ? i : Int(x.z>=2N)
                y=max(d-x.z,x.d)
                m,r=get(g,k,(x.z,y))
                g[k]=(min(m,x.z),max(r,y))
            end
            out=minimum(z+f[min(t+5,n)+1,r+1] for (z,r) in values(g))
            f[t+1,d+1]=max(f[t+1,d+1],out)
        end
    end
    f[1,1]
end
function check112(N,n,kind,mode)
    graph=graph109(d073(N,n),kind,0,3,3,2)
    adjusted=[[merge(z,(w=[merge(x,(i=mode==:bit ? Int(x.z>=2N) : x.i,)) for x in z.w],)) for z in layer] for layer in graph]
    first(adapt109(adjusted,1,mode==:bit ? :entry : mode;amount=6))
end
function run112()
    rows=NamedTuple[]
    for N in (3,4,8,16,32),kind in (:joint,:independent)
        E=rules112(N,kind)
        for q in (1,2,8,32),mode in (:none,:bit,:full)
            n=q*length(E)
            v=solve112(E,N,n,mode)
            @assert v==2q*(mode==:none ? 2 : N+1)
            if N<=4 && q<=2
                @assert v==check112(N,n,kind,mode)
            end
            push!(rows,(;N,kind,q,mode,n,lower=v,upper=v,unit=2,status="EXACT"))
        end
    end
    println(length(rows))
    write3("E112.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run112()
