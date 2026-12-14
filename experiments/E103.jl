include("E099.jl")
function balanced103(n,j,A,B,up=false)
    j==0 && return A^n
    j==n && return B^n
    k,r=divrem(n,j)
    X=A^(k-1)
    if up
        C=B*X
        return balanced103(j,r,C,C*A,false)
    end
    C=X*B
    balanced103(j,r,C,A*C,true)
end
function sign103(n,j)
    A,a=mat99(1,6)
    B,b=mat99(1,7)
    M=balanced103(n,j,A,B)
    D=a^(n-j)*b^j
    T=tr(M)
    d=(D-M[1,1])*(D-M[2,2])-M[1,2]*M[2,1]
    @assert d!=0
    (d>0 && T<2D) ? -1 : 1
end
function check103()
    A=[2 3;5 7].*big(1)
    B=[7 2;1 9].*big(1)
    for n=1:64,j=0:n,up in (false,true)
        f=up ? cld : fld
        M=Matrix{BigInt}(I,2,2)
        for i=1:n
            M=M*(f(i*j,n)>f((i-1)*j,n) ? B : A)
        end
        @assert M==balanced103(n,j,A,B,up)
    end
end
function case103(q)
    _,a,b=critical99(1,q)
    lo=0
    hi=q
    while hi>lo+1
        j=(lo+hi)÷2
        if sign103(q,j)<0
            lo=j
        else
            hi=j
        end
    end
    left=sign103(q,lo)
    right=sign103(q,hi)
    @assert left<0<right && a<=lo
    x=6q+lo
    y=x+1
    lower=(x-2q)//(2*(x+2q))
    upper=(y-2q)//(2*(y+2q))
    row=(;q,a,b,lo,hi,left,right,x,y,lower,upper,status="BOUNDED")
    println(row)
    row
end
function run103()
    check103()
    write3("E103.csv",[case103(1<<j) for j in (4,8,12,16)])
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run103()
