include("E127.jl")
function run136()
    sqint(a,l,h)=sum(a[i]*a[j]*(h^(i+j-1)-l^(i+j-1))/(i+j-1) for i=1:3,j=1:3)
    mid=1//2
    t=sqint([0,4,-6],0//1,mid)+sqint([2,-4,2],mid,1//1)
    @assert t==1//6
    A=2a127*sqrt(I127(2)/3)
    L=5
    mn=(A/sqrt(I127(L))-(4-3sq127(a127)*I127(t))/L^2)/sqrt(2pi127)
    mx=a127/2+2sqrt(I127(2))/pi127
    a=I127(mn.l,mx.u)
    b=3/a
    write3("E136.csv",[(;L,t,lo=a.l,hi=a.u,rlo=b.l,rhi=b.u,status="BOUNDED")])
end
abspath(PROGRAM_FILE)==(@__FILE__) && run136()
