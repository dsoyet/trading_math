include("E154.jl")
const labels=("confirm","reverse","one","short","hold","banLoss","banGain","noAdd","stop","wins","ratio")
function flags(q,r)
    mask=n=w=l=pos=neg=0
    i=1
    while i<=5
        if q[i]==0
            i+=1
            continue
        end
        n+=1
        # prior increment, including the left buffer
        q[i]*r[i]<=0 && (mask|=1)
        q[i]*r[i]>=0 && (mask|=2)
        j=i
        gain=unit=0
        while j<=5 && q[j]*q[i]>0
            if j>i
                gain<=-2 && (mask|=256)
                if abs(q[j])>abs(q[j-1])
                    mask|=128
                    unit<0 && (mask|=32)
                    unit>0 && (mask|=64)
                end
                abs(q[j])>abs(q[j-1]) && (unit=0)
            end
            gain+=q[j]*r[j+1]
            unit+=sign(q[j])*r[j+1]
            j+=1
        end
        j-i>2 && (mask|=8)
        j-i<2 && (mask|=16)
        w+=gain>0
        l+=gain<0
        pos+=max(gain,0)
        neg+=max(-gain,0)
        i=j
    end
    n>1 && (mask|=4)
    2w<n && (mask|=512)
    l>0 && (w==0 || pos*l<2neg*w) && (mask|=1024)
    mask
end
function rules(r)
    v=zeros(Int,2048,6)
    for q in Iterators.product(ntuple(_->-2:2,5)...)
        p=profile(q,r,0,1)
        p.g>0 || continue
        m=flags(q,r)
        @assert (m&32!=0)==violates(q,r)
        for (j,s) in enumerate(budgets)
            p.b<=5s && (v[m+1,j]=max(v[m+1,j],p.g))
        end
    end
    # subset maximum over allowed violations
    for bit in 0:10,m in 0:2047
        b=1<<bit
        m&b==0 && continue
        for j in 1:6
            v[m+1,j]=max(v[m+1,j],v[m-b+1,j])
        end
    end
    reverse(v,dims=1)
end
function restrictions()
    io=IOBuffer()
    println(io,"rule,S,exact,p99,p95,gap")
    vs=rules.(artificial())
    for (i,name) in enumerate(labels), (j,s) in enumerate(budgets)
        a=[v[1,j] for v in vs]
        b=[v[1+(1<<(i-1)),j] for v in vs]
        println(io,join((name,s,count(a.>b),count(99a.>100b),count(95a.>100b),sum(a-b)),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E157.csv"),restrictions())
end
