include("../src/data.jl")
rows(name)=split.(readlines(joinpath(out,name*".csv"))[2:end],',')
nums(rs,j)=parse.(Float64,getindex.(rs,j))
function summarize()
    a=rows("E001")
    b=rows("E004")
    c=rows("E003")
    @assert length(a)==600 && length(b)==210 && length(c)==40
    @assert all(x->x[4]=="OPTIMAL",vcat(b,c))
    par=getindex.(split.(readlines(joinpath(data,"index.csv"))[2:end],','),3)
    atomic(joinpath(out,"summary.txt")) do io
        report(x...)=println(io,join(map(v->v isa AbstractFloat ? round(v;sigdigits=6) : v,x)," "))
        report("E001 model parameter mean variance lag1 square_lag1 tail3")
        for d=1:6, j=1:(d==1 ? 1 : 5)
            start=(d-1)*100+20*(j-1)+1
            group=a[start:start+(d==1 ? 99 : 19)]
            report(d,par[start],(mean(nums(group,k)) for k=2:6)...)
        end
        report("E003 max certificate error, raw violation, pair gap, peak RSS bytes")
        report((maximum(nums(c,j)) for j in (10,11,12,9))...)
        report("E004 n K reps target mean bias SD SE mean_uniform_upper maximum_error")
        for n in (100,1000,10000), k in (1,2,5)
            g=filter(x->x[2]==string(n)&&x[3]==string(k),b)
            v=nums(g,5)
            report(n,k,length(g),g[1][6],mean(v),mean(nums(g,7)),std(v),std(v)/sqrt(length(v)),mean(nums(g,8)),maximum(nums(g,9)))
        end
    end
end
summarize()
