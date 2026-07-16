

    !记录流场参数以便续算
    subroutine FlowRecord()
    use MODULE_CFD
    implicit none
    integer m
    character*600 StepName1,StepName2,NSDataName !stepName1记录实时间迭代步数，stepName2记录虚时间迭代步数，NSDataName保留文件名

    !write(StepName1,"(I6)") SSJBS; write(StepName2,"(I9)") XSJBS                    !将实时间步数和虚时间步数写入字符串
    !StepName1 = adjustl(StepName1); StepName1 = '_'//StepName1                      !adjustl 移动字符串左对齐,去掉前面的空格
    !StepName2 = adjustl(StepName2); StepName2 = '_'//StepName2
    NSDataName = "./Input/XuSuan/NSData"
    !if(XSJBS > 0) NSDataName = trim(NSDataName)//trim(StepName1)//trim(StepName2)    !trim去掉后面的空格

    open(1,file = trim(NSDataName),form = 'unformatted')    !写入文件
    if(XSJBS == 0) ZDCZ_E = 1.
    write(1) ZDCZ_E
    write(1) (YSBL(:,m), m = 1,WGZS(WGTSZS))    !写入流场变量
    if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) write(1) (VC(m), m = 1,WGZS(WGTSZS))    !SA
    if((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) write(1) (KWT(:,m), m = 1,WGZS(WGTSZS))  !KW SST
    if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) write(1) (GAMMAT(m),RETHETA2(m), m = 1,WGZS(WGTSZS))
    close(1)
    end subroutine FlowRecord





    !非定常结果的保存以便续算
    subroutine UnsteadyValueSave()
    use MODULE_CFD
    implicit none
    integer i,m

    open(1,file = './Input/XuSuan/UnstPara',form = 'unformatted')

    do i = 1,JDZS(WGTSZS)   !写入坐标
        write(1) ZB_JD1(:,i),ZB_JD2(:,i)
    enddo
    do m = 1,WGZS(WGTSZS)   !写入网格体积
        write(1) WGTJ1(m),WGTJ2(m)
    enddo
    do m = 1,WGZS(WGTSZS)   !写入流场
        write(1) YSBL1(:,m),YSBL2(:,m)
    enddo
    if((NXJSLX >= 20) .and. (NXJSLX < 30)) then
        VC2(:) = VC1(:); VC1(:) = VC(:)
        do m = 1,WGZS(WGTSZS)   !写入SA模型工作变量
            write(1) VC1(m),VC2(m)
        enddo
    endif
    if((NXJSLX >= 30) .and. (NXJSLX < 40)) then
        KWT2(:,:) = KWT1(:,:); KWT1(:,:) = KWT(:,:)
        do m = 1,WGZS(WGTSZS)   !写入SST模型的变量
            write(1) KWT1(:,m),KWT2(:,m)
        enddo
    endif
    if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then
        GAMMAT2(:) = GAMMAT1(:); GAMMAT1(:) = GAMMAT(:)
        RETHETA22(:) = RETHETA21(:); RETHETA21(:) = RETHETA2(:)
        do m = 1,WGZS(WGTSZS)  !写入转捩模型的变量
            write(1) GAMMAT1(m),RETHETA21(m),GAMMAT2(m),RETHETA22(m)
        enddo
    endif
    close(1)
    end subroutine UnsteadyValueSave
