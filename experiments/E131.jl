include("E127.jl")
function calc131(m)
    K=m÷2
    T=pi127/(2asin127(sqrt(I127(1)/(2m))))
    @assert T.u<m
    neg=pos=I127(0)
    for l=1:m-1
        d=2m-l-1
        U=2*(1/sqrt(I127(l))-1/sqrt(I127(l+1)))/(pi127*sqrt(I127(d)))
        @assert l>T.u || l<T.l
        if l<=K && l>T.u
            neg=neg+(l-T)*U*4*sqrt(I127(l))/sqrt(2*pi127*pi127*d*(d-2l))
        elseif l>K && l<T.l
            neg=neg+(T-l)*U/2
        elseif l>K+1 && l>T.u
            V=I127(m-l)*(m-1)/(2d)
            R=2*(l-K-1)*K/((l-1)*V)
            x=sqrt(R/(1+R))
            # atan(sqrt(R)) = asin(x). Only the positive terms are needed.
            a=b=x
            for j=1:8
                a=a*x*x*(2j-1)^2/(2j*(2j+1))
                b=b+a
            end
            pos=pos+(l-T)*U*(1-I127(2)/d)*b/pi127
        end
    end
    lower=(pos-neg).l
    (;m,positive=pos.l,negative=neg.u,lower,upper=1,status=lower>0 ? "POSITIVE" : "OPEN")
end
function run131()
    rows=NamedTuple[]
    for m=5:2:4095
        now()<limit3 || return
        push!(rows,calc131(m))
    end
    write3("E131.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run131()
