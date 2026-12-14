include("phase3.jl")
include("read3.jl")
function plan63(y)
    best=-1
    choices=Int[]
    count=0
    function visit(t,M,profit,path)
        if t>length(y)
            count+=1
            if profit>best
                best=profit
                choices=copy(path)
            end
            return
        end
        for z=0:4
            x=z//16
            events=(1-x,1+(1+y[t])*x,1+y[t]*x)
            peak=M
            valid=true
            for e in events
                peak=max(e,peak)
                valid &= 4e>=3peak
            end
            if valid
                push!(path,z)
                visit(t+1,peak/last(events),profit+y[t]*z,path)
                pop!(path)
            end
        end
    end
    visit(1,1//1,0,Int[])
    # upper endpoint of admissible initial peak excess by exact profit
    # count all suffixes by exact endpoint and profit in a separate dictionary
    hist=Dict((0,1//3)=>1)
    for a in reverse(y)
        next=empty(hist)
        for ((p,u),n) in hist,z=0:4
            x=z//16
            x>u*(1+a*x) && continue
            w=min((1-4x)/3,a*x+u*(1+a*x))
            key=(p+a*z,w)
            next[key]=get(next,key,0)+n
        end
        hist=next
    end
    @assert best==maximum(first,keys(hist)) && count==sum(values(hist))
    greedy=0
    p=0//1
    for a in y
        z=floor(Int,4-12p)
        greedy+=a*z
        p=max(p-a*z//16,z//16)/(1+a*z//16)
    end
    @assert greedy<=best<=4sum(y)
    (;word=join(y,':'),best,greedy,reset=4sum(y),floor=4sum(y),count,witness=join(choices,':'))
end
function run63()
    now()<limit3 || return
    write3("E063.csv",[plan63(1 .+9digits(i;base=2,pad=6)) for i=0:63])
    rows=NamedTuple[]
    for n in (1,4,16,64,256,1024),mode in (:zero,:small,:all,:oneN,:fourN,:low,:high,:target)
        r=get(Dict(:zero=>0.,:small=>1/64,:all=>1.,:oneN=>1/n,:fourN=>min(1.,4/n)),mode,0.)
        C=1.
        earnings=paid=0.
        for t=1:n
            x=min(1.,C/4)
            @assert 4*(C-x)>=3C-1e-10 && 4*(C+x)>=3*(C+2x)-1e-10
            w=mode==:target ? max(0.,C+x-2) : mode==:low ? min(x,.125) : mode==:high ? min(x,.25) : (1-r)*x
            C+=x-w
            earnings+=x
            paid+=w
            @assert abs(C+paid-1-earnings)<1e-8
        end
        push!(rows,(;n,mode,C,paid,earnings,annual=earnings/n))
    end
    write3("E063-cash.csv",rows)
end
run63()
