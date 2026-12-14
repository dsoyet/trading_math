include("E085.jl")
cdf85(x)=ccall((:erfc,Base.Math.libm),Float64,(Float64,),-x/sqrt(2))/2
function theory85(k,a)
    σ=sqrt(778/3375)
    β=k/4
    b=a/4
    tail(t)=cdf85((b-β*t)/(σ*sqrt(t)))-exp(2β*b/σ^2)*cdf85((-b-β*t)/(σ*sqrt(t)))
    tail(1.),mean(tail((i-.5)/32768) for i=1:32768)
end
function summary85()
    check85()
    groups=Dict{NTuple{4,Int},Vector{NTuple{6,Float64}}}()
    for block=1:16
        file="E085-$block.csv"
        rows=rows3(file)
        @assert length(rows)==512*27
        for j=1:512
            i=(block-1)*512+j
            rr=rows[27j-26:27j]
            @assert length(unique((r.n,r.k,r.a) for r in rr))==27
            for r in rr
                @assert r.i==i && 0<=r.lo<=r.hi<=r.n && 0<=r.lower<=r.value<=r.upper<=r.full
                z=get!(groups,(div(i-1,4096),r.n,r.k,r.a),NTuple{6,Float64}[])
                push!(z,(r.value==r.full,r.value/r.full,r.lower/r.full,r.upper/r.full,r.lo==r.n,r.hi==r.n))
            end
            for t=1:3
                v=reshape([r.value for r in rr[9t-8:9t]],3,3)
                @assert all(diff(v;dims=1).>=0) && all(diff(v;dims=2).<=0)
            end
        end
    end
    result=NamedTuple[]
    for ((batch,n,k,a),z) in sort(collect(groups);by=first)
        @assert length(z)==4096
        prob,ratio,lower,upper,lo,hi=ntuple(j->mean(t[j] for t in z),6)
        p,r=theory85(k,a)
        push!(result,(;batch,n,k,a,prob,ratio,lower,upper,lo,hi,p=round(p;digits=10),r=round(r;digits=10)))
    end
    @assert length(result)==54
    write3("E085-summary.csv",result)
    foreach(println,filter(t->t.k==0 && t.a==2,result))
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary85()
