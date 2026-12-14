include("phase3.jl")
include("read3.jl")
function cases153(p,q,b)
    N=18
    v=zeros(Int128,b,N+1)
    v[1,1]=1
    risk=zeros(Int128,1<<(N+1))
    function visit(n,m)
        n==N && return
        for a=0:1
            r=a==0 ? p : q
            z=(m<<1)+a
            v[1,n+2]=(16-r)*(v[1,n+1]+v[2,n+1])
            for j=2:b
                v[j,n+2]=r*v[j-1,n+1]+(j==b ? 0 : (16-r)*v[j+1,n+1])
            end
            risk[z]=16risk[m]+r*v[b,n+1]
            visit(n+1,z)
        end
    end
    visit(0,1)
    rows=NamedTuple[]
    for n=b:N
        base=1<<n
        hit=zeros(Int128,n)
        mask=zeros(Int,n)
        ways=zeros(Int,n)
        for z=1:base-2
            t=risk[base+z]
            @assert t==risk[base+Int(bitreverse(UInt(z))>>(64-n))]
            m=count_ones(z)
            if t>hit[m]
                hit[m]=t
                mask[m]=z
                ways[m]=0
            end
            t==hit[m] && (ways[m]+=1)
        end
        for m=1:n-1
            x=[risk[base+(((1<<m)-1)<<j)] for j=0:n-m]
            push!(rows,(;p,q,b,n,m,hit=hit[m],mask=mask[m],ways=ways[m],block=maximum(x),offset=argmax(x)-1,
                matches=count(==(hit[m]),x),front=first(x),back=last(x),middle=x[1+(n-m)÷2],status="EXACT"))
        end
    end
    rows
end
function run153()
    a=NamedTuple[]
    for (p,q) in ((1,2),(1,7),(3,7),(6,7)),b=2:9
        now()+Second(10)<limit3 || error("deadline")
        append!(a,cases153(p,q,b))
    end
    write3("E153.csv",a)
    println((length(a),count(t->t.block<t.hit,a),count(t->t.middle<t.hit,a),count(t->t.ways>t.matches,a)))
    for f in (t->t.block<t.hit,t->t.middle<t.hit)
        z=filter(f,a)
        isempty(z) || println(argmin(t->t.n,z))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run153()
