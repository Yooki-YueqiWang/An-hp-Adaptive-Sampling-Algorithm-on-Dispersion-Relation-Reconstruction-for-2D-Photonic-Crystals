%%
warning off
addpath(strcat('..',filesep))
warning on

load('T.mat')
load('P.mat')
load('N2.mat')
load('N1.mat')
load('N.mat')
load('BOUN.mat')
load('element.mat')
load('kw0_28.mat')
load('boundary.mat')
Nkw0=28;
load('kw20503.mat')%
load('zz_28.mat')

kw0=kw0(1:10,:);
for i=1:1
    [kw0,element,boundary,~] ...
        = refineRGB(kw0,element,boundary,[],1:size(element,1));
end

[edge2nodes_new,element2edges_new,~] = provideGeometricData(element,boundary,[]);
tol=0.01;c1=5;c2=1;c3=1;

n=length(element);
loopk=ones(n,1);%1.*2

%%
e1 = 1;
e2 = 8.9;%介电常数
mode = 0;%0代表TE模，1代表TM模
epsilon = 1:N;epsilon(1:N1)=e2;epsilon(N1+1:end)=e1;

A1=getA1(epsilon,mode,T,P);A2=getA2(epsilon,mode,T,P);A3=getA3(epsilon,mode,T,P);A4=getA4(epsilon,mode,T,P);
BB=getB(epsilon,mode,T,P);
    for i=length(BOUN):-1:1
        BB(BOUN(2,i),:)=BB(BOUN(1,i),:) + BB(BOUN(2,i),:);  BB(:,BOUN(2,i))=BB(:,BOUN(1,i)) + BB(:,BOUN(2,i));
        BB(BOUN(1,i),:)=[];
        BB(:,BOUN(1,i),:)=[];
    end
% % % %%
% % % band_derivative=[];
% % % band_derivative(1,:)=zeros(1,6);
% % zz_new=zz(:,1:10);
% % for ii=11:28
% %     k=kw0(ii,:);
% %     A=A1+k(1)*A2+k(2)*A3+(k(1)^2+k(2)^2)*A4;
% %     for i=length(BOUN):-1:1
% %         A(BOUN(2,i),:)=A(BOUN(1,i),:) + A(BOUN(2,i),:);  A(:,BOUN(2,i))=A(:,BOUN(1,i)) + A(:,BOUN(2,i));
% %         A(BOUN(1,i),:)=[];
% %         A(:,BOUN(1,i))=[];
% %     end
% %     [d,v] = eigs(A+8*BB,BB,6,'sm');%d=n*6
% %     v1=real(diag(v-8));
% %     vv = v1.^0.5/(2*pi);%
% %     zz_new=[zz_new,sort(v1)] ;
% % %     for i=1:6
% % %         deri=band_function_derivative(d(:,i),k,A2,A3,A4,BB,BOUN,vv(i));
% % %         band_derivative(ii,i)=max(deri);
% % %     end
% % end
% % %  load('uuMatrix.mat')
load('band_derivative28.mat')
%%
zz=zz.^0.5/(2*pi);
% % % kw0=kw0(1:10,:);zz=zz(:,1:10);
for iii=1:12
marked = P1error_indicator2(element,kw0,zz,band_derivative);
[~,kw_new,element_new,boundary_new]=refineNVB1(kw0(1:Nkw0,:),element,boundary,[],marked);%marked
Nkw1=length(kw_new);
[edge2nodes_new,element2edges_new,~] = provideGeometricData(element_new,boundary_new,[]);
[a,b]=ismember(kw0,kw_new,'rows');
bb=find(b~=0);
zz_new=zz(:,bb);

for i=1:length(element_new)
        plot([kw_new(element_new(i,1),1),kw_new(element_new(i,2),1),kw_new(element_new(i,3),1),kw_new(element_new(i,1),1)],...
            [kw_new(element_new(i,1),2),kw_new(element_new(i,2),2),kw_new(element_new(i,3),2),kw_new(element_new(i,1),2)]);hold on 
%  txt = num2str(i);
%         text((kw_new(element_new(i,1),1)+kw_new(element_new(i,2),1)+kw_new(element_new(i,3),1))/3,(kw_new(element_new(i,1),2)+kw_new(element_new(i,2),2)+kw_new(element_new(i,3),2))/3,txt)
end

m=length(edge2nodes_new);
for ii = Nkw0+1:Nkw1
    k=kw_new(ii,:);
    A=A1+k(1)*A2+k(2)*A3+(k(1)^2+k(2)^2)*A4;
    for i=length(BOUN):-1:1
        A(BOUN(2,i),:)=A(BOUN(1,i),:) + A(BOUN(2,i),:);  A(:,BOUN(2,i))=A(:,BOUN(1,i)) + A(:,BOUN(2,i));
        A(BOUN(1,i),:)=[];
        A(:,BOUN(1,i))=[];
    end
    [d,v] = eigs(A+8*BB,BB,6,'sm');%d=n*6
    v1=real(diag(v-8));
    vv = v1.^0.5/(2*pi);%
    zz_new=[zz_new,sort(vv)] ;
    for i=1:6
        deri=band_function_derivative(d(:,i),k,A2,A3,A4,BB,BOUN,vv(i));
        band_derivative(ii,i)=max(deri);
    end
end

element=element_new;
boundary=boundary_new;
zz=zz_new;
Nkw0=Nkw1;
kw0=kw_new;
% plot(kw0(:,1),kw0(:,2),'ro');
n=length(element);
loopk=ones(n,1);%.*2


piggy=num2str(iii);
sss=sprintf(strcat('save P1refine',piggy,'APPRO_2sqrt.mat'));
eval(sss);

end