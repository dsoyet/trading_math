include("phase3.jl")
include("read3.jl")
rows=rows3("E061.csv")
@assert length(unique(t->(t.i,t.rho,t.c,t.h),rows))==length(rows)==1728
s=NamedTuple[]
for ((rho,c,h,group),g) in groups3(t->(t.rho,t.c,t.h,1+(t.i>32)),rows)
    @assert length(g)==32
    for t in g
        @assert t.p>=t.m>=t.q && -1<=t.q<=t.p<=1
        @assert t.h*t.m-1e-10<=t.a-t.v<=t.h*t.p+1e-10
        @assert t.h*t.q-1e-10<=t.v-t.b<=t.h*t.m+1e-10
    end
    v=mean(t.v for t in g)
    chi=mean((t.p-t.q)/(2h) for t in g)
    chi2=mean((t.a+t.b-2t.v)/h^2 for t in g)
    push!(s,(;rho,c,h,group,v,chi,chi2,product=v*chi))
end
write3("summary061.csv",s)
