include("phase3.jl")
include("read3.jl")
function case130(k,l)
    m=2k+1
    n=m+l+1
    B=zeros(Rational{BigInt},n,l+2)
    for i=1:l+2
        B[i:i+m-1,i].=1
    end
    y=zeros(Rational{BigInt},n)
    y[k+2:k+1+l].=1
    a=(B'*B)\(B'*y)
    z=y-B*a
    @assert B'*z==zeros(l+2) && reverse(a)==a
    counts=[length(i:m:n) for i=1:m]
    t=[sum(y[i:m:n]) for i=1:m]
    h=sum(t.//counts)/sum(1 .//counts)
    @assert all(z[i]==(t[mod1(i,m)]-h)/counts[mod1(i,m)] for i=1:n)
    if l>=m
        u=y-(B[:,2]+B[:,end-1])/2
        v=B'*u
        @assert first(v)==last(v)==0 && minimum(v)>=0 && maximum(v)>0
    end
    (;k,m,l,right=last(a),inside=minimum(a[2:end-1]),var=sum(abs2,z),coeff=join(a,':'),status="EXACT")
end
function run130()
    rows=[case130(k,l) for k=1:5 for l=1:4(2k+1)]
    write3("E130.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run130()
