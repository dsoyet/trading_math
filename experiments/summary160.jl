include("E160.jl")
function rows160(csv)
    lines=split(chomp(replace(csv,"\r"=>"")),'\n')
    key=Tuple(Symbol.(split(lines[1],',')))
    function maker(v)
        NamedTuple{key}(ntuple(i->key[i]==:model ? Symbol(v[i]) : parse(Int,v[i]),length(key)))
    end
    map(l->maker(split(l,',')),lines[2:end])
end
read160(f)=read(joinpath(@__DIR__,"../results",f*".csv"),String)
loss160(x)=x.C-x.D-x.A+x.L
gain160(x)=x.C-x.E-x.A+x.G
both160(x)=x.C+x.Z-x.D-x.E
signs160(v)=join((count(>(0),v),count(iszero,v),count(<(0),v)),"/")
function dist160(v)
    w=sort(v)
    join((first(w),w[cld(length(w),2)],w[cld(9length(w),10)],last(w)),"/")
end
const pairs160=((:A,:B),(:A,:C),(:C,:D),(:C,:E),(:C,:B),(:A,:L),(:A,:G),(:C,:F),(:Z,:F))
function group160(data,z,e,m=e;n=5,h=2,lim=256)
    filter(x->x.model==z && x.equity==e && x.peak==m && x.n==n && x.cap==h && x.id<=lim,data)
end
function report160(data,extra,start)
    io=IOBuffer()
    put(xs...)=println(io,"|",join(xs,"|"),"|")
    function header(title,txt,cols)
        println(io,"\n## ",title,"\n\n",txt,"\n")
        put(split(cols)...)
        put(fill("---",length(split(cols)))...)
    end
    println(io,"# E160–161 建仓模式配对图表\n\nP 峰值，R 本金。编号为模型及权益/峰。除注明外均为五期两手、零费、共同平移，256 路。金额为跨路求和。")
    groups=[(string(z,e,"/",m),group160(data,z,e,m)) for z in (:P,:R) for (e,m) in states160 if z==:R || 5e>=4m]
    println(io,"\n每格约 5 单位。左侧为 C−D，右侧为 A−L，数字为精确合计。\n\n~~~")
    for (name,xs) in groups
        a=sum(x.C-x.D for x in xs)
        b=sum(x.A-x.L for x in xs)
        bar(u)=rpad(repeat("█",round(Int,u/5)),20)
        println(io,rpad(name,10),bar(a),lpad(a,4),"   ",bar(b),lpad(b,4))
    end
    println(io,"~~~")
    header("收益与阶段","阶段按自由 A 对无账户下限 U 判断。强为不足 95%，过渡为至少 95% 但未达 U，释放为达到正 U。","状态 A B C D E F L G Z 强/过渡/释放/无正机会")
    for (name,xs) in groups
        put(name,[sum(x[Symbol(k)] for x in xs) for k in names160]...,
            join((count(x->100*x.A<95*x.U,xs),count(x->95*x.U<=100*x.A<100*x.U,xs),
            count(x->x.U==x.A>0,xs),count(x->x.U==0,xs)),"/"))
    end
    header("逐路差值","相对值为差值合计除以左项合计，单位 %。胜/平/负按左项相对于右项计。分布为最小/中位/九成分位/最大，取上整秩。末列为右项达到左项 100/99/95% 的条数，含零基准。","状态 差值 合计 相对% 胜/平/负 分布 达标")
    for (name,xs) in groups,(l,r) in pairs160
        v=[x[l]-x[r] for x in xs]
        put(name,string(l,"−",r),sum(v),round(100sum(v)/sum(x[l] for x in xs),digits=2),signs160(v),dist160(v),
            join([count(x->100*x[r]>=t*x[l],xs) for t in cuts160],"/"))
    end
    header("相对于自由 A 的可达性","各格依次为精确、99%、95% 可达路径数，分母 256，含零基准。","状态 B C D E F L G Z")
    for (name,xs) in groups
        put(name,[join([count(x->100*x[Symbol(k)]>=t*x.A,xs) for t in cuts160],"/") for k in names160[2:end]]...)
    end
    header("耦合","每格为净和、正/零/负路径数、最小/中位/九成分位/最大。新增必要为 A=L 且 C>D。完全替代为 C=D=E>Z。","状态 浮亏交互 浮盈交互 互补量 新增必要 完全替代")
    cell(v)=string(sum(v)," (",signs160(v),") ",dist160(v))
    for (name,xs) in groups
        put(name,cell(loss160.(xs)),cell(gain160.(xs)),cell(both160.(xs)),count(x->x.A==x.L && x.C>x.D,xs),count(x->x.C==x.D==x.E>x.Z,xs))
    end
    header("替代路径与增持贡献","第二列为 A=L 且 C>D 路径上的 C−D 总和。先开亏为 E−Z，后开亏为 C−D，均分取二者平均。符号检验为非平路径独立等概率正负假设下的双侧精确概率，不合并状态。","状态 新增必要缺口 先开亏 后开亏 均分亏 均分盈 持平 总增持 符号概率")
    for (name,xs) in groups
        v=loss160.(xs)
        n=count(!iszero,v)
        k=min(count(>(0),v),count(<(0),v))
        prob=min(1.0,Float64(2sum(binomial(big(n),i) for i in 0:k)/big(2)^n))
        firstloss=sum(x.E-x.Z for x in xs)
        lastloss=sum(x.C-x.D for x in xs)
        share=(firstloss+lastloss)/2
        put(name,sum(x.C-x.D for x in xs if x.A==x.L),firstloss,lastloss,share,
            sum(x.C-x.Z for x in xs)-share,sum(x.Z-x.F for x in xs),sum(x.C-x.F for x in xs),round(prob,sigdigits=4))
    end
    header("阶段内比较","起点分组。再入要求 40 峰上已精确释放、回吐后不足 95%。已释放组用权益 160。过渡组另列，样本极少。","组别 路数 A−B A−C C−D A−L C−E C−B胜平负")
    for z in (:P,:R)
        top=group160(data,z,40)
        for (label,e,m,pred) in (("强",5,5,x->100*x.A<95*x.U),("过渡",5,5,x->95*x.U<=100*x.A<100*x.U),
                ("释放",160,160,x->x.A==x.U>0),("再入",z==:P ? 32 : 5,40,x->top[x.id].A==x.U && 100*x.A<95*x.U))
            xs=filter(pred,group160(data,z,e,m))
            isempty(xs) && continue
            put(string(z,label),length(xs),[sum(x[l]-x[r] for x in xs) for (l,r) in pairs160[[1,2,3,6,4]]]...,signs160([x.C-x.B for x in xs]))
        end
    end
    header("同目标启动成本","正 U 路径，目标为所列百分比乘 U。各格为相对 A 无额外成本/有限正额外成本/永不可达条数，括号为有限额外利润合计。","模型 门槛 B C D E F L G Z")
    for z in (:P,:R),t in cuts160
        xs=filter(x->x.n==5 && x.cap==2 && x.model==z && x.percent==t && x.target>0,start)
        function startup(k)
            v=[x[k]-x.A for x in xs if x[k]>=0]
            string(count(iszero,v),"/",count(>(0),v),"/",length(xs)-length(v)," (",sum(v),")")
        end
        put(z,t,[startup(Symbol(k)) for k in names160[2:end]]...)
    end
    header("窗口与层级","同前 64 路，后两列为各交互量合计及正/零/负和分布。","模型 E 期/手 A A−B A−C C−D A−L C−E C−B胜平负 浮亏交互 浮盈交互")
    for z in (:P,:R),e in (5,20,160),n in (5,7),h in (2,3)
        xs=group160(data,z,e;n=n,h=h,lim=64)
        put(z,e,string(n,"/",h),sum(x.A for x in xs),[sum(x[l]-x[r] for x in xs) for (l,r) in pairs160[[1,2,3,6,4]]]...,
            signs160([x.C-x.B for x in xs]),cell(loss160.(xs)),cell(gain160.(xs)))
    end
    header("入场延迟与交易费","三阶差为加上统一入场延迟不确定性后浮亏交互的变化，按相同 K 的零费基准配对。","模型 E 费/K/延迟 A A−B A−C C−D A−L C−E 浮亏交互 三阶差")
    for z in (:P,:R),e in (5,20,160)
        jobs=group160(extra,z,e)
        for (c,k,d) in ((0,1,0),(0,1,1),(0,0,0),(0,0,1),(1,1,0))
            xs=c==0 && k==1 && d==0 ? group160(data,z,e) : filter(x->(x.fee,x.K,x.delay)==(c,k,d),jobs)
            base=k==1 ? group160(data,z,e) : filter(x->x.K==0 && x.delay==0,jobs)
            @assert getproperty.(xs,:id)==getproperty.(base,:id)
            put(z,e,join((c,k,d),"/"),sum(x.A for x in xs),[sum(x[l]-x[r] for x in xs) for (l,r) in pairs160[[1,2,3,6,4]]]...,
                cell(loss160.(xs)),d==1 ? cell(loss160.(xs).-loss160.(base)) : "—")
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../PHASE4_BUILD_CHARTS.md"),report160(rows160.(read160.(("E160","E161","E160-start")))...))
end
