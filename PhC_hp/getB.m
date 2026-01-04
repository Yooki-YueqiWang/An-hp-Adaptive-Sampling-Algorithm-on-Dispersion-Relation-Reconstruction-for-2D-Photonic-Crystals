function B=getB(epsilon,mode,T,P)
numnod=length(P);numel=length(T);
 B = zeros(numnod,numnod);
 for e = 1:numel %同一维的情况，按单元来扫描
      ke = elemforce2d(T(e,:),P,epsilon(e),mode);%计算单元刚度矩阵A
      sctr = T(e,:);
      B(sctr,sctr) = B(sctr,sctr) + ke;
end