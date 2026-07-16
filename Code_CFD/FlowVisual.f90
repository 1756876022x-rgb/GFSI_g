    !后处理
    subroutine FlowVisual()
    use MODULE_CFD
    implicit none
    real*8 Cp,Cf(2:4),vctrT(2:4),Cmu,ftr,Ti,VgrdF(2:4)
    integer i,j,k,kj,m,ib,mb,nf,nn,jd,L1,L2,L3,L4,nk,isfbc
    integer GrdNodSum,GrdNod(100)
    character*600 FlowName,StepName

    if(XSJBS == 0 .and. savedata == 1) then
        isfbc = -1
    else
        isfbc = 0
    endif

    !输出边界流场
    if((XSJBS > 0) .or. (isfbc == -1)) then
        if(XSJBS > 0) open(5,file = './Output/BoundaryFlow.plt')
        if(isfbc == -1) then     !非定常
            write(StepName,"(I6)") SSJBS
            StepName = adjustl(StepName); StepName = '_'//StepName      !adjustl 移动字符串左对齐，去掉前面的空格
            FlowName = "./Output/BoundaryFlow"
            FlowName = trim(FlowName)//trim(StepName)//'.plt'
            open(5,file = FlowName)
        endif
        do k = 1,BJZS   !分段写
            nn = 0; GrdNodSum = 0
            do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
                if(WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1) <= 4) cycle

                call HanNodDel_bj2(mb,GrdNodSum,GrdNod)    !将边界网格面上的悬点删除, Mesh
                if(GrdNodSum <= 4) cycle

                do j = WGSYJDXH_BJ(mb-1)+3,WGSYJDXH_BJ(mb)-1
                    nn = nn+1   !计算数目
                enddo
            enddo

            !四种计算模型的头文件(输出量的意义与英文名称相匹配)
            !(NXJSLX==0)Euler;(NXJSLX>0)层流;(NXJSLX>20)含湍流模型无转捩;(NXJSLX >= 20)转捩模型
            if(NXJSLX == 0) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Cp'
            if((NXJSLX > 0) .and. (NXJSLX < 10)) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Cp,Cf'
            if((NXJSLX >= 20) .and. (ZLMX_TL == 0)) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Cp,Cf,Mut'
            if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Cp,Cf,Mut,gama,ReT'

            write(5,*) 'zone t="zone',k,'"'
            write(5,*) 'n=',JDZS_BJ(k)-JDZS_BJ(k-1),',e= ',WGZS_BJ(k)-WGZS_BJ(k-1)+nn,',zonetype=fequadrilateral' 
            write(5,*) 'datapacking=block'
            if(NXJSLX == 0) write(5,*) 'varlocation=([4-11]=cellcentered)'
            if((NXJSLX > 0) .and. (NXJSLX < 10)) write(5,*) 'varlocation=([4-12]=cellcentered)'
            if((NXJSLX >= 20) .and. (ZLMX_TL == 0)) write(5,*) 'varlocation=([4-14]=cellcentered)'
            if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) write(5,*) 'varlocation=([4-15]=cellcentered)'
            write(5,*) 'fefaceneighborscomplete=yes'

            !依次输出各节点x,y,z三个方向的坐标，各方向的坐标按部件依次输出（输出数据格式为单列）
            do kj =2,4  !x,y,z
                do ib = JDZS_BJ(k-1)+1, JDZS_BJ(k) 
                    i = JD_BJDYJD(ib)
                    write(5,"(E16.9,2X)") ZB_JD(kj,i)
                enddo
            enddo

            !依次输出各节点x,y,z三个方向的坐标，各方向的坐标按部件依次输出（输出数据格式为单列）
            do kj =1,5  !rho,u,v,w,P
                do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k) 
                    m = WG_BJDYWG(mb)
                    write(5,"(E16.9,2X)") YSBL(kj,m)
                enddo
            enddo

            !依次按部件输出各网格点的马赫数
            do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k)   !Ma
                m = WG_BJDYWG(mb)
                ftr = sqrt(YSBL(1,m)/(GAMMA_NS*YSBL(5,m)))
                write(5,"(E16.9,2X)") (.slqm. YSBL(2:4,m)) * ftr
            enddo

            !依次按部件输出各网格点的温度
            do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k)   !T
                m = WG_BJDYWG(mb)
                if(YSBL(1,m) > 1.E-25) Ti = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
                write(5,"(E16.9,2X)") Ti
            enddo

            !依次按部件输出各网格点的Cp
            do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k)   !Cp
                m = WG_BJDYWG(mb)
                Cp = 2./LLMHS/LLMHS*(YSBL(5,m)-1./GAMMA_NS)
                write(5,"(E16.9,2X)") Cp
            enddo

            !依次按部件输出各网格点的Cf
            if(NXJSLX > 0) then   !计算Cf
                do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k)
                    m = WG_BJDYWG(mb)
                    if(SFKY_WG(m) /= 0) then
                        write(5,"(E16.9,2X)") Cp
                        cycle
                    endif

                    !查找格心对应的壁面网格，计算网格移动速度VgrdF(仅对非定常情况)
                    VgrdF(:)=0.
                    if(SSJBS > DCDDCS)then
                        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                            nf = WGSYM(j)
                            if(MLJWG(2,nf) < 0 .and. MLJWG(2,nf) > -100) then
                                call Vgrdf_Node(nf,VgrdF)
                                exit
                            endif
                        enddo
                    endif

                    !速度梯度=速度/网格点到物面最小距离（修改：流场速度-壁面速度）
                    vctrT(:) =(YSBL(2:4,m)-VgrdF(2:4))/DWMZXJL(m)
                    Ti = GAMMA_NS*YSBL(5,m)/YSBL(1,m)

                    !Sutherland公式计算网格点的粘性系数
                    CMu = (Ti**1.5)*(LLWD+110)/(Ti*LLWD+110)

                    !计算无量纲化粘性系数（两种不同的模型）
                    if(NXJSLX < 10) ftr = 2./LLMHS/LLMHS*CMu/LNS    !层流
                    if(NXJSLX >= 20) ftr = 2./LLMHS/LLMHS*(TLNX(m)+CMu)/LNS !湍流
                    Cf(:) = ftr*vctrT(:)

                    write(5,"(E16.9,2X)") (.slqm. Cf(:))
                enddo
            endif

            !依次按部件输出各网格点的湍流粘性
            if(NXJSLX >= 20) then !Tmu
                do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k) 
                    m = WG_BJDYWG(mb)
                    write(5,"(E16.9,2X)") TLNX(m)
                enddo
            endif

            !依次按部件输出各网格点的转捩模型gamma参数
            if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) then    !gamma
                do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k) 
                    m = WG_BJDYWG(mb)
                    write(5,"(E16.9,2X)") GAMMAT(m)
                enddo
            endif

            !依次按部件输出各网格点的转捩模型Retheta参数
            if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) then    !Retheta
                do mb = WGZS_BJ(k-1)+1, WGZS_BJ(k) 
                    m = WG_BJDYWG(mb)
                    write(5,"(E16.9,2X)") RETHETA2(m)
                enddo
            endif

            !输出网格拓扑
            do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)   !输出网格拓扑

                !将边界网格面上的悬点删除
                call HanNodDel_bj2(mb,GrdNodSum,GrdNod)    !将边界网格面上的悬点删除

                if(GrdNodSum == 4) then
                    write(5,*) GrdNod(1:4)-JDZS_BJ(k-1)
                    cycle
                endif

                !全转为三角形
                jd = WGSYJDXH_BJ(mb-1)+1
                L1 = WGSYJD_BJ(jd)-JDZS_BJ(k-1)
                do jd = WGSYJDXH_BJ(mb-1)+2,WGSYJDXH_BJ(mb)-1
                    write(5,*) L1,WGSYJD_BJ(jd)-JDZS_BJ(k-1),WGSYJD_BJ(jd+1)-JDZS_BJ(k-1),L1
                enddo
            enddo
        enddo
        close(5)
    endif


    if((XSJBS == 0) .and. (isfbc /= -1)) return

    if(XSJBS > 0) open(5,file = './Output/Flow.plt')

    if(isfbc == -1) then     !非定常
        write(StepName,"(I6)") SSJBS
        StepName = adjustl(StepName); StepName = '_'//StepName      !adjustl 移动字符串左对齐，去掉前面的空格
        FlowName = "./Output/Flow"
        FlowName = trim(FlowName)//trim(StepName)//'.plt'
        open(5,file = FlowName)
    endif
    do k = 1,WGTSZS     !分套输出
        nn = 0
        do m = WGZS0(k-1)+1,WGZS0(k)
            if(SFKY_WG(m) /= 0) nn = nn+1
        enddo

        if(NXJSLX < 10) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T'
        if((NXJSLX >= 20) .and. (ZLMX_TL == 0)) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Mut'
        if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) write(5,*) 'variables=x,y,z,Ru,u,v,w,P,Ma,T,Mut,gama,ReT'

        write(5,*) 'zone t="zone',k,'"'
        write(5,*) 'n=',JDZS(k)-JDZS(k-1),',e= ',WGZS0(k)-WGZS0(k-1)-nn,',zonetype=febrick' 
        write(5,*) 'datapacking=block'
        if(NXJSLX < 10) write(5,*) 'varlocation=([4-10]=cellcentered)'
        if((NXJSLX >= 20) .and. (ZLMX_TL == 0)) write(5,*) 'varlocation=([4-11]=cellcentered)'
        if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) write(5,*) 'varlocation=([4-13]=cellcentered)'
        write(5,*) 'fefaceneighborscomplete=yes'

        !依次输出各节点的x,y,z坐标
        do kj =2,4
            do i = JDZS(k-1)+1, JDZS(k) 
                write(5,"(E16.9,2X)") ZB_JD(kj,i)
            enddo
        enddo

        !依次输出各格心处的状态变量rho,u,v,w,P
        do kj =1,5
            do m = WGZS(k-1)+1, WGZS(k) 
                if(SFKY_WG(m) == 0) write(5,"(E16.9,2X)") YSBL(kj,m)
            enddo
        enddo

        !依次输出各格心的马赫数
        do m = WGZS(k-1)+1, WGZS(k)
            if(SFKY_WG(m) == 0) then
                ftr = sqrt(YSBL(1,m)/(GAMMA_NS*YSBL(5,m)))
                write(5,"(E16.9,2X)") (.slqm. YSBL(2:4,m)) * ftr
            endif
        enddo

        !依次输出各格心的温度
        do m = WGZS(k-1)+1, WGZS(k)
            if(YSBL(1,m) > 1.E-25) Ti = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
            if(SFKY_WG(m) == 0) write(5,"(E16.9,2X)") Ti
        enddo

        !依次输出各格心的湍流粘性度
        if(NXJSLX >= 20) then
            do m = WGZS(k-1)+1, WGZS(k)
                if(SFKY_WG(m) == 0) write(5,"(E16.9,2X)") TLNX(m)
            enddo
        endif

        !依次输出各格点转捩参数gamma,Retheta
        if((NXJSLX >= 20) .and. ((ZLMX_TL == 1) .or. (ZLMX_TL == 2))) then
            do m = WGZS(k-1)+1, WGZS(k) 
                if(SFKY_WG(m) == 0) write(5,"(E16.9,2X)") GAMMAT(m)
            enddo
            do m = WGZS(k-1)+1, WGZS(k) 
                if(SFKY_WG(m) == 0) write(5,"(E16.9,2X)") RETHETA2(m)
            enddo
        endif

        !输出网格拓扑
        do m = WGZS(k-1)+1,WGZS(k)
            if(SFKY_WG(m) /= 0) cycle

            call ReGrid3D(m,GrdNodSum,GrdNod)   !重构网格
            write(5,*) GrdNod(1:8)-JDZS(k-1)
        enddo
    enddo
    close(5)
    end subroutine FlowVisual