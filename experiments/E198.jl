include("E192.jl")
function evidence198()
    io=IOBuffer()
    println(io,"K,pct,path,t,price,mass,den,H,add,blindLow,blindHigh,right,carry")
    for k in 0:1,pct in (false,true),t in 2:5,n in 0:(1<<t)-1
        s=[isodd(n>>i) ? 1 : -1 for i in 0:t-1]
        path=join(ifelse.(s.>0,"U","D"))
        findfirst("UU",path)==(t-1:t) || continue
        u=count_ones(n)
        good,bad=3^(1+u),3^(t-u)
        law=heap192(distribution192(good,bad))
        x=start192(0,40,pct)
        for i in 1:t
            x=move192(x,Int(i>1),1,s[i],k,40,pct)
            @assert x[2]>=0
        end
        for h in (6-t,6),add in (false,true)
            a=Case192(;k,pct,h,add,first=:new,actual=law)
            b=Case192(;k,pct,h,add,first=:new,actual=law,belief=heap192(distribution192()))
            c=Case192(;k,pct,h,add,first=:carry,actual=law)
            v=solve192(a)
            w=solve192(b)
            early=node192(c,0,1,x,x,1,0,0,1)
            @assert w.low<=w.high<=v.obj
            println(io,join((k,Int(pct),path,t,4sum(s),(good+bad)*4^(6-t),law[1],h,
                             Int(add),w.low,w.high,v.obj,early.obj),","))
        end
    end
    String(take!(io))
end

function first199(d,b,pct,k,add)
    z=-4-2d
    q=2
    for h in 1:6
        # exact risk allowance in units of 1/200
        room=200*(z+b)-(pct ? 200-b : 200)*max(0,z)
        a=min(add ? 8 : q,2fld(room+400q,2400))
        a<q && return -1
        z+=4a-(2+k)*(a-q)
        q=a
        z>=24 && return h
    end
    -1
end
function evidence199()
    io=IOBuffer()
    println(io,"D,pct,K,add,H1,H2,H3,H4,H5,H6")
    for d in 0:4:12,pct in (false,true),k in 0:1,add in (false,true)
        vals=map(1:6) do t
            findfirst(b->1<=first199(d,b,pct,k,add)<=t,1:200)
        end
        println(io,join((d,Int(pct),k,Int(add),map(x->something(x,-1),vals)...),","))
    end
    String(take!(io))
end
function evidence200()
    io=IOBuffer()
    println(io,"D,K,pct,cost,add,lock3,lock6,choose,open")
    for d in (0,4),k in 0:1,pct in (false,true),cost in (0,2),add in (false,true)
        values=map((:lock,:lock,:choose,:open),(3,6,6,6)) do style,h
            solve192(Case192(;d,k,pct,cost,add,h,style,b=64)).obj
        end
        @assert max(values[1],values[2])<=values[3]<=values[4]
        println(io,join((d,k,Int(pct),cost,Int(add),values...),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E200.csv"),evidence200())
    write(joinpath(@__DIR__,"../results/E198.csv"),evidence198())
    write(joinpath(@__DIR__,"../results/E199.csv"),evidence199())
end
