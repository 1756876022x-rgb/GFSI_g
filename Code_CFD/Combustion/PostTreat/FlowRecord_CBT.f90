    !记录流场参数以便续算
    subroutine FlowRecord_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer m
    character*600 StepName1,StepName2,NSDataName !stepName1记录实时间迭代步数，stepName2记录虚时间迭代步数，NSDataName保留文件名

    !write(StepName1,"(I6)") SSJBS; write(StepName2,"(I9)") XSJBS                    !将实时间步数和虚时间步数写入字符串
    !StepName1 = adjustl(StepName1); StepName1 = '_'//StepName1                      !adjustl 移动字符串左对齐,去掉前面的空格
    !StepName2 = adjustl(StepName2); StepName2 = '_'//StepName2
    NSDataName = "./Input/XuSuan/CBTData"
    !if(XSJBS > 0) NSDataName = trim(NSDataName)//trim(StepName1)//trim(StepName2)    !trim去掉后面的空格

    open(1,file = trim(NSDataName),form = 'unformatted')    !写入文件
    if(XSJBS == 0) ZDCZ_E = 1.
    write(1) ZDCZ_E
    write(1) (YSBL(:,m), m = 1,WGZS(WGTSZS))    !写入流场变量
    write(1) (ZFBL(:,m),m = 1,WGZS(WGTSZS))     !写入组分变量

    close(1)
    end subroutine FlowRecord_CBT