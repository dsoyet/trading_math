include("phase3.jl")
include("read3.jl")
function direct92(ls,δ,k,v,c;alltimes=false)
    q=length(ls)
    shifts=δ==0 ? [(i,i) for i=-1:1] : [(i,j) for i=-1:1 for j=-1:1]
    scenarios=0
    low=typemax(Int)
    amount=capital=0
    for mask=0:(1<<q)-1
        count_ones(mask)<=k || continue
        durations=alltimes ? Iterators.product(fill(shifts,q)...) : (nothing,)
        for z in durations
            total=peak=0
            scenarios+=1
            for i=1:q
                s=isodd(mask>>(i-1)) ? -1 : 1
                len=ls[i]+(alltimes ? z[i][2]-z[i][1] : -s*δ)
                @assert len>0
                for t=0:len+1
                    total+=t==0 || t>len ? -c : s*v
                    peak=max(peak,total)
                    amount=max(amount,peak-total)
                    capital=max(capital,3peak-4total)
                end
            end
            low=min(low,total)
        end
    end
    (;low,amount,capital,scenarios)
end
# Compress every exact error count separately, with each normal duration
# minimized and each reversed duration maximized.
function compressed92(ls,δ,k,v,c)
    # Minimum balance, maximum current drop and maximum (3peak-4balance)
    states=Dict(0=>(0,0,0))
    amount=capital=0
    for l in ls
        next=empty(states)
        for (used,(e,d,f)) in states,bad=0:min(k-used,1)
            x=e
            y=d
            z=f
            for r in (-c,(1-2bad)*v*(l+(2bad-1)*δ),-c)
                x+=r
                y=max(0,y-r)
                z=max(-x,z-4r)
                amount=max(amount,y)
                capital=max(capital,z)
            end
            a,b,h=get(next,used+bad,(x,y,z))
            next[used+bad]=(min(a,x),max(b,y),max(h,z))
        end
        states=next
    end
    (;low=minimum(first,values(states)),amount,capital)
end
function small92(δ,k)
    m=2+δ
    n=12
    plan=Int[]
    plans=scenarios=positive=0
    function visit(t)
        r=direct92(plan,δ,k,2,1;alltimes=true)
        s=compressed92(plan,δ,k,2,1)
        plans+=1
        scenarios+=r.scenarios
        @assert (r.low,r.amount,r.capital)==(s.low,s.amount,s.capital)
        positive+=r.low>0
        for a=t:n-m,b=a+m:n
            push!(plan,b-a)
            visit(b+2)
            pop!(plan)
        end
    end
    visit(0)
    (;δ,k,plans,scenarios,positive,status="EXACT")
end
function long92(δ,k,j,n)
    v=2
    m=2+δ
    d=e=2+v*δ
    g=2
    B=2+k*e+v*j
    period=[fld(j,k)+(i<=mod(j,k)) for i=1:k]
    ls=Int[]
    t=0
    if j>=k*m
        while true
            l=period[mod1(length(ls)+1,k)]
            t+l<=n || break
            push!(ls,l)
            t+=l+g
        end
    end
    r=compressed92(ls,δ,k,v,1)
    @assert r.amount<=B
    maxl=fld(B-e,v)
    upper=0
    if j>=k*m
        for q=2k+1:fld(n+g,m+g)
            S=min(n+g-q*g,fld(q-2,k)*j+(2+mod(q-2,k))*maxl)
            upper=max(upper,v*S-q*d-cld(2v*k*S,q))
        end
    end
    lower=max(0,r.low)
    @assert lower<=upper
    (;δ,k,j,n,B,pattern=join(period,':'),q=length(ls),raw=r.low,draw=r.amount,lower,upper,
        status=lower==upper ? "EXACT" : "BOUNDED")
end
function entry92(C)
    possible=findfirst(l->l+8+4<=C÷4 && 17+8<=(C+l-8+4)÷4,9:40)
    firstlen=isnothing(possible) ? 0 : 8+possible
    rows=NamedTuple[]
    for l=9:16
        ls=[l;fill(9,63)]
        r=compressed92(ls,0,1,1,4)
        accounts=typemax(Int)
        required=0
        for bad=0:64
            bal=peak=0
            for j=1:64
                for y in (-4,fill(j==bad ? -1 : 1,ls[j])...,-4)
                    bal+=y
                    peak=max(peak,bal)
                    required=max(required,3peak-4bal)
                end
            end
            accounts=min(accounts,bal)
        end
        @assert (r.low,r.capital)==(accounts,required)
        @assert (required<=C)==(4*(l+12)<=C && 100<=C+l-4)
        push!(rows,(;C,l,firstlen,required,profit=accounts,ok=Int(required<=C),status="REPLAY"))
    end
    valid=filter(z->z.ok==1,rows)
    @assert firstlen==(isempty(valid) ? 0 : minimum(z->z.l,valid))
    rows
end
function run92()
    write3("E092-small.csv",[small92(δ,k) for δ in (0,2) for k=1:2])
    write3("E092.csv",[long92(δ,k,(2+δ)*k+j,n) for δ in (0,2) for k=1:2 for j in (-1,0,1,3) for n in (128,1024,8192)])
    write3("E092-entry.csv",reduce(vcat,entry92.(92:96)))
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run92()
