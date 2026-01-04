function A1=getA1(epsilon,mode,T,P)
numnod=length(P);numel=length(T);
 A1 = zeros(numnod,numnod);
 for e = 1:numel %同一维的情况，按单元来扫描
      ke = elemstiff2d1(T(e,:),P,epsilon(e),mode);%计算单元刚度矩阵A
      sctr = T(e,:);
      A1(sctr,sctr) = A1(sctr,sctr) + ke;
end