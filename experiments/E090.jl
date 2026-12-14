include("E067.jl")
function losing90(r,s,t,j)
    acc=zero(eltype(r))
    for k=t:-1:t-j+1
        acc+=s*r[k]
        acc<0 || return false
    end
    true
end
function model90(x,H,h,weight;openstart=false)
    n=length(x)-2
    @assert H<=1 && minimum(weight)>=0 && sum(weight)>0
    z=Int128.(priceunit67*x)
    r=z[2:end-1]
    M=Model(HiGHS.Optimizer)
    set_silent(M)
    set_attribute(M,"threads",1)
    set_attribute(M,"solver","ipm")
    set_time_limit_sec(M,120.)
    vars=VariableRef[]
    obj=BigInt[]
    rows=Tuple{Bool,Float64,Vector{Tuple{Int,Float64}},ConstraintRef}[]
    function add(eq,b,args)
        expr=AffExpr(0.)
        for (i,c) in args
            add_to_expression!(expr,c,vars[i])
        end
        ref=eq ? @constraint(M,expr==b) : @constraint(M,expr<=b)
        push!(rows,(eq,b,args,ref))
    end
    source=Tuple{Int,Float64}[]
    inc=Dict{Tuple{Int,Int,Int},Vector{Int}}()
    outg=empty(inc)
    ages(t)=openstart ? [collect(1:min(h,t-1));h+1] : collect(1:min(h+1,t))
    for t=1:n,s in (-1,1),j in ages(t),ss in (t==n ? (0,) : (-1,1))
        e=length(vars)+1
        for _=1:5
            push!(vars,@variable(M,lower_bound=0,upper_bound=1))
            push!(obj,big(0))
        end
        f,u,a,v,b=e:e+4
        obj[a]=sum(big(s)*weight[k]*z[t+k-1] for k=1:3)
        push!(get!(outg,(t,s,j),Int[]),f)
        if t==1
            push!(source,(f,1.))
            add(true,0.,[(u,1.)])
        end
        add(false,0.,[(a,1.),(f,-1.)])
        add(false,0.,[(u,1.),(f,-H)])
        add(false,0.,[(v,1.),(f,-H)])
        add(false,0.,[(u,1.),(a,-s*x[t+1]),(v,-1.)])
        if t<n
            add(false,0.,[(b,1.),(f,-1.)])
            jj=ss==s ? min(h+1,j+1) : 1
            push!(get!(inc,(t+1,ss,jj),Int[]),f)
            if s==ss && j<=h && losing90(r,s,t,j)
                add(false,0.,[(b,1.),(a,-1.)])
            end
        else
            add(true,0.,[(b,1.)])
        end
    end
    add(true,1.,source)
    for key in sort(collect(keys(inc))), (i,j) in ((0,0),(3,1),(4,2))
        add(true,0.,vcat([(f+i,1.) for f in inc[key]],[(f+j,-1.) for f in outg[key]]))
    end
    S=sum(weight)
    @objective(M,Max,sum(Float64(obj[i]//(big(S)*priceunit67))*vars[i] for i in eachindex(vars)))
    (;M,rows,obj,S)
end

function upper90(net,mult)
    (;rows,obj,S)=net
    @assert length(rows)==length(mult)
    residual=[a*(1<<34) for a in obj]
    extra=big(0)
    for ((eq,b,terms,_),k) in zip(rows,mult)
        @assert eq || k>=0
        scale=big(k)*S
        extra+=scale*Int128(b*priceunit67)
        for (i,c) in terms
            residual[i]-=scale*Int128(c*priceunit67)
        end
    end
    (extra+sum(max(v,0) for v in residual))//(big(S)*priceunit67*(1<<34))
end

function solve90(x,H,h,w;openstart=false)
    net=model90(x,H,h,w;openstart)
    sec=@elapsed optimize!(net.M)
    status=termination_status(net.M)
    @assert has_duals(net.M) status
    mult=[max(eq ? typemin(Int) : 0,round(Int,-dual(ref)*(1<<34))) for (eq,_,_,ref) in net.rows]
    upper=upper90(net,mult)
    (;sec,status,upper,mult)
end
function small90()
    for i=1:4
        x=rand(Xoshiro(1210000+i),[-4,-3,-2,-1,1,2,3,4],9)
        r=x[2:end-1]
        V=0
        for q in Iterators.product(ntuple(_->-2:2,7)...)
            isempty(fifoqueue(r,q)) || continue
            loss=j=s=0
            for t=1:7
                loss=max(0,loss-r[t]*q[t])
                loss>2 && break
                side=q[t]!=0 ? sign(q[t]) : t<7 && q[t+1]!=0 ? -sign(q[t+1]) : 1
                j=side==s ? j+1 : 1
                s=side
                if t<7 && s*q[t+1]>abs(q[t])
                    @assert !losing90(r,s,t,j)
                end
            end
            loss<=2 || continue
            V=max(V,sum(q[t]*sum(x[t:t+2]) for t=1:7))
        end
        for h=1:2
            ans=solve90(Float64.(x),1.,h,[1,1,1])
            @assert ans.upper>=V//6
            println((i,h,V//6,Float64(ans.upper)))
        end
    end
end
function input90(i)
    row=only(filter(r->r.i==i && r.H==.25,rows3("../phase2/E039-$(mod1(i,4)).csv")))
    x=randn(Xoshiro(2110000+i),4098)
    @assert hash3(x)==row.hash
    x,round.(Int,(1<<30)*[row.left,row.center,row.right])
end
function run90(i,h)
    x,w=input90(i)
    path=joinpath(phase3,"E090.csv")
    seen3(path,"$i,$h") && return
    now()+Minute(3)<limit3 || return
    z=solve90(x,.25,h,w)
    println((i,h,z.status,z.sec,Float64(z.upper)))
    checkpoint3(path,(;i,h,status=z.status,seconds=z.sec,upper=Float64(z.upper),dual=join(z.mult,':')))
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    small90()
    isempty(ARGS) || run90(parse(Int,ARGS[1]),parse(Int,ARGS[2]))
end
