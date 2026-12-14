include("phase3.jl")
include("read3.jl")
function rates74(x,c)
    n=length(x)
    unit=Int128(2)^80
    r=Int128.(x*unit)
    fee=Int128(c*unit)
    @assert maximum(abs,x)<16 && n==256
    V=fill(-fee,2)
    L=zeros(Int128,2,2,n)
    for t=n:-1:1
        prev=copy(V)
        for i=1:2
            a=(t==1 ? 0 : 2i-3)
            val=ntuple(j->prev[j]+r[t]*(2j-3)-fee*abs(2j-3-a),2)
            V[i]=maximum(val)
            for j=1:2
                L[i,j,t]=V[i]-val[j]
            end
        end
    end
    i=1
    flips=0
    q=Int[]
    for t=1:n
        j=argmin(view(L,i,:,t))
        push!(q,2j-3)
        flips+=t>1 && i!=j
        i=j
    end
    @assert sum(r.*q)-fee*(2+2flips)==V[1]==V[2]
    (;L,flips,unit,v=V[1]/unit)
end
function hist74(L,p,unit,outer)
    n=size(L,3)
    maxcost=4096
    a=zeros(maxcost+1,2)
    b=similar(a)
    a[1,1]=1.
    for t=1:n
        fill!(b,0.)
        for i=1:2,j=1:2
            w=t==1 ? .5 : i==j ? p : 1-p
            loss=L[i,j,t]
            v=Int(outer ? fld(loss,unit÷1024) : cld(loss,unit÷1024))
            v>maxcost && continue
            @inbounds for k=1:maxcost+1-v
                b[k+v,j]+=w*a[k,i]
            end
        end
        a,b=b,a
    end
    cumsum(a[:,1]+a[:,2])
end
function run74()
    rows=NamedTuple[]
    for i=1:32
        z=randn(Xoshiro(4810000+i),256)
        for j=2:256
            z[j]=.6z[j-1]+.8z[j]
        end
        for side in (-1,1),c in (0.,.25)
            now()<limit3 || return
            x=copy(z)
            x[2:2:end].*=side
            (;L,flips,unit,v)=rates74(x,c)
            for p in (.2,.5,.8)
                lo=hist74(L,p,unit,false)
                hi=hist74(L,p,unit,true)
                base=.5*p^(255-flips)*(1-p)^flips
                @assert minimum(lo)>0 && lo[1]>=base*(1-1e-12)
                for b in (256,1024,4096)
                    @assert lo[b+1]<=hi[b+1]*(1+1e-12)
                    push!(rows,(;i,side,c,p,b,v,flips,base,lo=lo[b+1],hi=hi[b+1]))
                end
            end
        end
    end
    write3("E074.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run74()
