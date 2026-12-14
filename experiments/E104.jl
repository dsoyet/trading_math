include("E103.jl")
const q104=1<<36
function mat104(r,l)
    P=[3+r 1-r;3-3r 1+3r]./4
    z=big(27)//25
    Diagonal([z^(1-l),z^(1+l)])*P
end
function log104(A,mode)
    d=(A[1,1]-A[2,2])^2+4A[1,2]*A[2,1]
    setrounding(BigFloat,mode) do
        Rational{BigInt}(log((BigFloat(tr(A))+sqrt(BigFloat(d)))/2))
    end
end
function product104(A,B,q,j,mode)
    setrounding(BigFloat,mode) do
        X=BigFloat.(A)
        Y=BigFloat.(B)
        M=balanced103(q,j,X,Y)
        @assert all(x->isfinite(x) && x>0,M)
        M
    end
end
function sign104(A,B,q,j)
    L=product104(A,B,q,j,RoundDown)
    U=product104(A,B,q,j,RoundUp)
    @assert all(L.<=U)
    if max(U[1,1],U[2,2])<1
        ok=setrounding(BigFloat,RoundDown) do
            (1-U[1,1])*(1-U[2,2])
        end
        out=setrounding(BigFloat,RoundUp) do
            U[1,2]*U[2,1]
        end
        ok>out && return -1
    end
    max(L[1,1],L[2,2])>1 && return 1
    ok=setrounding(BigFloat,RoundUp) do
        (1-L[1,1])*(1-L[2,2])
    end
    out=setrounding(BigFloat,RoundDown) do
        L[1,2]*L[2,1]
    end
    @assert ok<out
    1
end
function root104(r)
    u=6
    @assert log104(mat104(r,u),RoundUp)<0
    while log104(mat104(r,u+1),RoundUp)<0
        u+=1
    end
    A=mat104(r,u)
    B=mat104(r,u+1)
    @assert log104(B,RoundDown)>0
    q=1
    j=0
    if r<=0
        a,b=log104(A,RoundDown),log104(A,RoundUp)
        c,d=log104(B,RoundDown),log104(B,RoundUp)
    end
    while q<q104
        q*=2
        j=2j+1
        if r>0
            s=sign104(A,B,q,j)
        elseif (q-j)*b+j*d<0
            s=-1
        else
            @assert (q-j)*a+j*c>0
            s=1
        end
        s==1 && (j-=1)
    end
    u*q+j
end
function check104()
    r=big(1)//5
    A,B=mat104(r,6),mat104(r,7)
    for q=1:24,j=0:q
        L=product104(A,B,q,j,RoundDown)
        U=product104(A,B,q,j,RoundUp)
        M=balanced103(q,j,A,B)
        @assert all(Rational{BigInt}.(L).<=M) && all(M.<=Rational{BigInt}.(U))
        @assert sign104(A,B,q,j)==sign103(q,j)
    end
end
function run104()
    setprecision(BigFloat,256) do
        check104()
        base=root104(big(0)//1)
        u,j=divrem(base,q104)
        z=big(27)//25
        w(l)=(z^(2l)-1)/(z^(2l)+3)
        a,b=w(u),w(u+1)
        F(l,mode)=log104(mat104(big(0)//1,l),mode)
        ds=(F(u+1,RoundDown)-F(u,RoundUp),F(u+1,RoundUp)-F(u,RoundDown))
        @assert 2j>q104
        rows=NamedTuple[]
        for s in (-1,1),k in (6,10,14,18,22)
            r=big(s)//(1<<k)
            x=root104(r)
            slopes=[-3*((1-t)*a^2+t*b^2-(s>0 ? (1-t)*(b-a)^2 : 0))/d for
                t in (big(j)//q104,big(j+1)//q104) for d in ds]
            dl=floor(Int,minimum(slopes)*10^9)
            dh=ceil(Int,maximum(slopes)*10^9)
            low=(s*(x-base)-1)*(1<<k)//q104
            high=(s*(x-base)+1)*(1<<k)//q104
            push!(rows,(;s,k,q=q104,base,x,low,high,dl,dh,status="BOUNDED"))
            println((s,k,base/q104,x/q104,Float64(low),Float64(high),dl,dh))
        end
        write3("E104.csv",rows)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run104()
