function A3=getA3(epsilon,mode,T,P)
numnod=length(P);numel=length(T);
 A3 = zeros(numnod,numnod);
 for e = 1:numel %同一维的情况，按单元来扫描
      ke = elemstiff2d3(T(e,:),P,epsilon(e),mode);%计算单元刚度矩阵A
      sctr = T(e,:);
      A3(sctr,sctr) = A3(sctr,sctr) + ke;
end