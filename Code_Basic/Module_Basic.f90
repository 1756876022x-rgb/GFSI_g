    module Module_Basic
    implicit none

    INTEGER, SAVE :: KJWS,JCZS !KJWS�ռ�ά��,JCZS��������
    INTEGER, SAVE :: JSFS      !���㷽ʽ�����������񲻶��Ƕ������������������ɶ�
    INTEGER, SAVE :: SFXS      !�Ƿ�����
    INTEGER, SAVE :: SSJBS,SSJBS0
    
    INTEGER, SAVE :: ifexit,savedata
    
    REAL*8,ALLOCATABLE, SAVE :: PTAO(:,:)   !CFD �� GFSI ��������

    TYPE BJ_TYPE
        REAL*8,ALLOCATABLE :: GYWY_SAVE(:)
        REAL*8,ALLOCATABLE :: GYHS_SAVE(:,:)        
        REAL*8,ALLOCATABLE :: GYQDL_SAVE(:,:)
    ENDTYPE

    TYPE(BJ_TYPE),ALLOCATABLE :: FSI_BJ(:)
    TYPE(BJ_TYPE),ALLOCATABLE :: SDOF_BJ(:)
    end