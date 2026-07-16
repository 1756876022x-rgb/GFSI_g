
    !后处理主函数，依次调用各个输出模块
    !输出模块包含：1、每次内迭代结束时，用于非定常续算的数据
    !              2、每隔指定步数（JGBS_LCBC），保存依次流场结果，用于定常或非定常内迭代续算
    !              3、输出各方程残值（包括最大残值，平均残值），文件输出结果取以10为底残值的对数
    !              4、分别输出壁面流场以及全流场数据，包含网格坐标（以及拓扑关系），状态变量，压力系数，摩擦力系数等参数
    !              5、输出壁面流体力给GFSI，用于流固耦合分析（分无粘和粘性两种情况）
    !              6、输出计算构型展向不同截面压力系数，摩擦力系数（截面的状态变量由左右两侧的节点值插值得）

    subroutine PostTreat()
    use MODULE_CFD
    use Module_CBT
    implicit none

    !残值计算
    if((XSJBS > 0) .and. (mod(XSJBS,JGBS_CZ) == 0)) then
        if(SFHXFY==0) then
            call ResidualTreat()
        else
            call ResidualTreat_CBT()
        endif
    endif

    !定常后处理
    if(SSJBS == 0) then

        !保存用于续算的数据
        if(mod(XSJBS,JGBS_LCBC) == 0) then
            if(SFHXFY==0) then
                call FlowRecord()        
            else
                call FlowRecord_CBT()
            endif
        endif

        !Tecplot流场显示
        if(mod(XSJBS,JGBS_LC) == 0)   then
            if(SFHXFY==0) then
                call FlowVisual()        
            else
                call FlowVisual_CBT()
            endif
        endif


        if(mod(XSJBS,JGBS_QDL) == 0) then

            !将格心值插值到节点,不处理物面边界条件
            !以免无法得到物面最近一层网格运动速度
            do WGTSDQ = 1,WGTSZS
                call RECONSTRNODPARA(1)
            enddo

            !输出截面数据
            call CpDistribution()                              

            !计算气动力数据
            call CalForce()                                    
        endif

        !判断是否计算终止
        open(0,file='DeleteToStop.txt',status='old',iostat=ifexit)
        close(0)

        !非定常
    else

        if(mod(XSJBS,JGBS_QDL) == 0) then

            !将格心值插值到节点,不处理物面边界条件
            !以免无法得到物面最近一层网格运动速度
            do WGTSDQ = 1,WGTSZS
                call RECONSTRNODPARA(1)
            enddo

            !输出截面数据
            call CpDistribution()                              

            !计算气动力数据
            call CalForce()                                    
        endif

        if(XSJBS == 0) then

            !输出物面流体力给GFSI
            call Force2GFSI()   

            !保存续算文件
            if(savedata == 1) then

                write(*,*)
                write(*,*) '  *************** Saving CFD data ...    SSJBS =',  SSJBS,  '***************'
                write(*,*)

                !保存用于计算非定常流动的数据
                if(SSJBS >= DCDDCS-1) call UnsteadyValueSave()     

                !保存用于续算的数据
                call FlowRecord()                                  

                !Tecplot流场显示
                call FlowVisual()                                  

            endif

        endif

    endif
    end subroutine PostTreat


