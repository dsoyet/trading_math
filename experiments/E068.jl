include("phase3.jl")
include("read3.jl")
include("../src/supplement.jl")
function enum68(h,m,l)
    x=[10;-3;[t==1 ? 1 : iseven(t) ? 1 : -1 for t=1:h+1]]
    n=length(x)
    L=2m+1
    v=cnt=firstmax=0
    idbest=-1
    E=zeros(Int,n+1)
    for id=0:L^n-1
        f=id
        old=b=pk=u=lengthmax=0
        for t=1:n
            y=f%L-m
            f÷=L
            b+=x[t]*y-4abs(y-old)
            old=y
            e=b-(t==n ? 4 : 2l)*abs(y)
            E[t+1]=e
            pk=max(pk,e)
            u=e==pk ? 0 : u+1
            lengthmax=max(lengthmax,u)
        end
        valid=true
        for s=1:n-h
            if maximum(view(E,s+1:s+h+1))<E[s]
                valid=false
                break
            end
        end
        @assert valid==(lengthmax<=h)
        valid || continue
        cnt+=1
        firstmax=max(firstmax,abs(id%L-m))
        if last(E)>v || idbest<0
            v=last(E)
            idbest=id
        end
    end
    @assert l!=0 || firstmax==0
    @assert l!=2 || v==2m
    (;h,m,l,cnt,v,firstmax,idbest)
end
function run68()
    data68=NamedTuple[]
    for h=0:6,m=1:2,l=0:2
        now()<limit3 || return
        push!(data68,enum68(h,m,l))
    end
    write3("E068.csv",data68)
    scan=NamedTuple[]
    for g=1:5,i in (1,13)
        z=d009(g,i)
        for j=-3:3
            r=Int128.(z.r[11+j:262+j].*Int128(2)^80)
            p=[Int128(0);cumsum(r)]
            hits=Int[]
            for s=1:240
                w=@view p[s+3:s+13]
                if p[s+1]>maximum(w) && p[s+2]<minimum(w) && 20*(p[s+1]-p[s+2])<Int128(2)^80
                    push!(hits,s)
                end
            end
            push!(scan,(;z.id,j,count=length(hits),lastforced=isempty(hits) ? 0 : last(hits)))
        end
    end
    write3("E068-scan.csv",scan)
end
run68()
