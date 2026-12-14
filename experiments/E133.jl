include("E132.jl")
function prob133(i,g,up)
    a=i-1-8g
    r=up ? max(a,-a-1) : max(-a,a+1)
    v=sq127(I127(r)/g)/2
    z=if up
        t=1+v/(1<<24)
        for _=1:24
            t=t*t
        end
        1/t
    else
        ex132(v)
    end
    q=z/(g*sqrt(2pi127))
    up ? q.u : q.l
end
@inline rnd133(x,up)=up ? nextfloat(x) : max(0.,prevfloat(x))
function move133!(B,A,p,pos,up;slow=false)
    n=length(p)
    for j=1:n
        u=0.
        i=pos ? n : 1
        for k in (pos ? (1:n) : (n:-1:1))
            # Smaller corner = i+j+k-3-3n/2 in mesh units.
            cutoff=3*(n÷2)-j-k+3
            if slow
                u=0.
                for h in (pos ? (n:-1:1) : (1:n))
                    l=h+j+k-3-3*(n÷2)
                    if pos ? (up ? l+3>0 : l>=0) : (up ? l<0 : l+3<=0)
                        u=rnd133(u+A[h,j],up)
                    end
                end
            elseif pos
                while i>=max(1,cutoff-2up)
                    u=rnd133(u+A[i,j],up)
                    i-=1
                end
            else
                while i<=min(n,cutoff-(up ? 1 : 3))
                    u=rnd133(u+A[i,j],up)
                    i+=1
                end
            end
            B[j,k]=rnd133(u*p[k],up)
        end
    end
end
function series133(g,up,h;check=false)
    n=16g
    p=[prob133(i,g,up) for i=1:n]
    A=[rnd133(x*y,up) for x in p,y in p]
    B=similar(A)
    function move(pos)
        move133!(B,A,p,pos,up)
        if check
            C=similar(B)
            move133!(C,A,p,pos,up;slow=true)
            @assert C==B
        end
    end
    move(false)
    A,B=B,A
    out=Float64[]
    for l=1:h
        move(true)
        A,B=B,A
        if l%3==0
            move(false)
            u=0.
            for v in B
                u=rnd133(u+v,up)
            end
            # 2*exp(-32)<1e-13; l+2 windows involve l+4 inputs.
            push!(out,up ? nextfloat(2u+(l+4)*1e-12) : 2u)
        end
    end
    out
end
function run133(;g=64,file="E133.csv")
    for up in (false,true)
        series133(2,up,6;check=true)
    end
    T=pi127/(2asin127(sqrt(I127(1)/6)))
    @assert 3<T.l<T.u<4
    x=case132(3,moments132(128)).bonus
    pre=I127(x,x)-(T-2)*(1/sqrt(I127(2))-1/sqrt(I127(3)))/(pi127*sqrt(I127(3)))
    a=only(series133(g,true,3))
    z=pre-(T-3)*I127(a,a)/2
    rows=NamedTuple[]
    for (i,p) in enumerate(series133(g,false,36))
        l=3i
        l>3 && (z=z+(l-T)*I127(p,p)/2)
        push!(rows,(;g,l,pmin=p,p3max=a,pre=pre.l,lower=z.l,upper=1,status=z.l>0 ? "POSITIVE" : "OPEN"))
    end
    write3(file,rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run133()
