include("E131.jl")
function ex132(x)
    a=1-x/(1<<24)
    @assert a.l>0
    for _=1:24
        a=a*a
    end
    a
end
function moments132(g)
    dx=I127(1)/g
    n=8g
    k=[ex132(sq127(dx*i)/4)/sqrt(4pi127) for i=1:2n]
    u=[dx*sum(k[i+j] for i=1:n) for j=1:n]
    v=[dx*dx*sum((i-1)*k[i+j] for i=1:n) for j=1:n]
    a=I127[]
    for l=1:4
        push!(a,2dx*sum(u[i]*v[i] for i=1:n))
        l<4 && (u=[dx*sum(k[abs(i-j)+1]*u[i] for i=1:n) for j=1:n])
    end
    a
end
function case132(m,I)
    T=pi127/(2asin127(sqrt(I127(1)/(2m))))
    K=m÷2
    d(l)=2m-l-1
    a(l)=sqrt(I127(l)/(d(l)*(d(l)-2l)))
    bonus=sum((T-l)*2*a(l)*I[l]*ex132(10*(I127(1)/(4d(l))+sq127(a(l))/6))/sqrt(2*pi127*pi127*d(l)) for l=1:K)
    base=m==3 ? -(T-3)/(2T)-(T-2)*(1/sqrt(I127(2))-1/sqrt(I127(3)))/(pi127*sqrt(I127(3))) : I127(calc131(m).lower,calc131(m).lower)
    lower=(bonus+base).l
    (;m,integral=I[K].l,bonus=bonus.l,base=base.l,lower,upper=1,status=lower>0 ? "POSITIVE" : "OPEN")
end
function run132()
    a=moments132(128)
    write3("E132.csv",[case132(m,a) for m=3:2:9])
end
abspath(PROGRAM_FILE)==(@__FILE__) && run132()
