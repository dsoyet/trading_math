include("E078.jl")
frac78(s)=begin
    u,v=parse.(Int,split(s,"//"))
    u//v
end
function check78(z)
    x=d050(z.i,z.side)
    @assert z.A>=z.B>=z.C>=0
    v=(z.A,z.B,z.C)
    cls=[parse.(Int,split(s,':'))[2:end] for s in split(z.classes,'|')]
    @assert all(maximum(y[j] for y in cls)==v[j] for j=1:3)
    z.C>0 || return
    @assert maximum(minimum(y[j]//v[j] for j=1:3) for y in cls)==frac78(z.rt)
    ts=[parse.(Int,split(s,':')) for s in split(z.word,'|')]
    @assert all(0<=a<=b-3<=13 && abs(d)==1 for (a,b,d) in ts)
    @assert all(ts[k][2]+2<=ts[k+1][1] for k=1:length(ts)-1)
    function gain(offsets)
        e=p=50
        for ((a,b,d),(u,w)) in zip(ts,offsets)
            for y in (-1,(2d*r for r in view(x,a+2+u:b+1+w))...,-1)
                e+=y
                p=max(p,e)
                @assert z.risk==0 || 10e>=9p
            end
        end
        e-50
    end
    common=minimum(gain(fill((u,u),length(ts))) for u=-1:1)
    function worst(kind)
        E=timing(1,kind)
        minimum(gain(w) for w in Iterators.product(fill(E,length(ts))...))
    end
    @assert min(common//z.A,worst(:joint)//z.B,worst(:independent)//z.C)==frac78(z.r)
end
function summary78()
    data=rows3("E078.csv")
    @assert length(data)==256
    foreach(check78,data)
    for (key,g) in groups3(t->(1+(t.i>32),t.risk),data)
        f=filter(t->t.C>0,g)
        println(key," n=",length(f)," strict=",count(t->frac78(t.r)<frac78(t.rt),f)," ",[(count(t->1000frac78(t.r)>=h,f),count(t->1000frac78(t.rt)>=h,f)) for h in (900,950,990,999,1000)])
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary78()
