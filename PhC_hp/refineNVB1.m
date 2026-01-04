function [id_old,coordinates,newElements,varargout] ...
           = refineNVB1(coordinates,elements,varargin)

%refineNVB: local refinement of finite element mesh by newest vertex
%           bisection, where marked elements are refined by bisec(3)
%
%Usage:
%
%[coordinates,elements,dirichlet,neumann] ...
%    = refineNVB1(coordinates,elements,dirichlet,neumann,marked)
%
%Comments:
%
%    refineNVB expects as input a finite element mesh described by the 
%    fields coordinates,elements,dirichlet and neumann. The vector 
%    marked contains the indices of elements which are refined by bisec(3).
%    Further elements will be refined by newest vertex bisection to obtain
%    a regular triangulation.  Note that elements(j,3) provides the index
%    of the newest vertex of the j-th element.
% 
%    The function returns the refined mesh in terms of the same data as
%    for the input.
%
%Remark:
%
%    This program is a supplement to the paper 
%    >> Efficient Implementation of Adaptive P1-FEM in Matlab <<
%    by S. Funken, D. Praetorius, and P. Wissgott. The reader should 
%    consult that paper for more information.   
%
%Authors:
% 
%    S. Funken, D. Praetorius, P. Wissgott  10-07-08

markedElements = varargin{end};

nE = size(elements,1);
%*** Obtain geometric information on edges
[edge2nodes,element2edges,boundary2edges{1:nargin-3}] ...
    = provideGeometricData(elements,varargin{1:end-1});
%*** Mark edges for refinement
edge2newNode = zeros(max(max(element2edges)),1);

max_edge=zeros(size(element2edges,1),1);
edgeID=[1:size(element2edges,1)]';
for i=1:size(element2edges,1)
    coor1=edge2nodes(element2edges(i,:),:);
    A=[coordinates(coor1(:,1),:)-coordinates(coor1(:,2),:)];
    e_length=sqrt(sum(A.^2,2));
    pig=find(e_length==max(e_length));
    if length(pig)>1
        pig=pig(1);
    end
    max_edge(i)=pig;
end
% edge2newNode(element2edges(markedElements,:)) = 1;
for i=1:length(markedElements)
    marked_e=markedElements(i);
    marked_edge=element2edges(marked_e,:);
    coor1=edge2nodes(marked_edge,:);
    A=[coordinates(coor1(:,1),:)-coordinates(coor1(:,2),:)];
    e_length=sqrt(sum(A.^2,2));
    id_edge=max_edge(marked_e);
edge2newNode(element2edges(markedElements(i),id_edge)) = 1;
end



markedEdge = edge2newNode(element2edges);
for i=1:size(element2edges,1)
    if (~markedEdge(i,max_edge(i)))&&(markedEdge(i,1)||markedEdge(i,2)||markedEdge(i,3)) 
    edge2newNode(element2edges(i,max_edge(i))) = 1;
    end
end
%*** Generate new nodes
edge2newNode(edge2newNode~=0) = size(coordinates,1) + (1:nnz(edge2newNode));
idx = find(edge2newNode);
coordinates(edge2newNode(idx),:) ...
    = (coordinates(edge2nodes(idx,1),:)+coordinates(edge2nodes(idx,2),:))/2;
%*** Refine boundary conditions
for j = 1:nargout-2
    boundary = varargin{j};
    if ~isempty(boundary)
        newNodes = edge2newNode(boundary2edges{j});
        markedEdges = find(newNodes);
        if ~isempty(markedEdges)
            boundary = [boundary(~newNodes,:); ...
                        boundary(markedEdges,1),newNodes(markedEdges); ...
                        newNodes(markedEdges),boundary(markedEdges,2)];
        end
    end
    varargout{j} = boundary;
end
%*** Provide new nodes for refinement of elements
newNodes = edge2newNode(element2edges);
%*** Determine type of refinement for each element
markedEdges = (newNodes~=0);
none = ~(markedEdges(:,1) | markedEdges(:,2) | markedEdges(:,3));
bisec1   = ( markedEdges(:,1) & ~markedEdges(:,2) & ~markedEdges(:,3) );
bisec12  = ( markedEdges(:,2) & ~markedEdges(:,1) & ~markedEdges(:,3) );
bisec13  = ( markedEdges(:,3) & ~markedEdges(:,2) & ~markedEdges(:,1) );

bisec2   = ( markedEdges(:,1) & markedEdges(:,2) & ~markedEdges(:,3) );
bisec22  = ( markedEdges(:,2) & ~markedEdges(:,1) & markedEdges(:,3) );
bisec23  = ( markedEdges(:,3) & ~markedEdges(:,2) & markedEdges(:,1) );

bisec3   = ( markedEdges(:,1) & markedEdges(:,2) & markedEdges(:,3) );
%*** Generate element numbering for refined mesh
idx = ones(nE,1);
idx(bisec1)   = 2; %*** bisec(1): newest vertex bisection of 1st edge
idx(bisec12)  = 2; %*** bisec(2): newest vertex bisection of 2nd edge
idx(bisec13)  = 2; %*** bisec(2): newest vertex bisection of 3rd edge
idx(bisec2)  = 3;
idx(bisec22)  = 3;
idx(bisec23)  = 3;
idx(bisec3)  = 4;
idx = [1;1+cumsum(idx)];
%*** Generate new elements
newElements = zeros(idx(end)-1,3);
newElements(idx(none),:) = elements(none,:);
id_old=idx(none);
newElements([idx(bisec1),1+idx(bisec1)],:) ...
    = [elements(bisec1,1),newNodes(bisec1,1),elements(bisec1,3); ...
       newNodes(bisec1,1),elements(bisec1,2),elements(bisec1,3)];
newElements([idx(bisec12),1+idx(bisec12)],:) ...
    = [elements(bisec12,1),newNodes(bisec12,2),elements(bisec12,3); ...
       elements(bisec12,1),elements(bisec12,2),newNodes(bisec12,2)]; 
newElements([idx(bisec13),1+idx(bisec13)],:) ...
    = [elements(bisec13,1),elements(bisec13,2),newNodes(bisec13,3); ...
       newNodes(bisec13,3),elements(bisec13,2),elements(bisec13,3)];

id1=[3,1,2];
d1=id1(max_edge(bisec2));%mae edge 对边点
d2=2;%两个有new node边的夹角的点
d3=1+2+3-d1-d2;%另外那个点
newElements([idx(bisec2),1+idx(bisec2),2+idx(bisec2)],:) ...
    = [diag(elements(bisec2,d1)),diag(elements(bisec2,d3)),diag(newNodes(bisec2,max_edge(bisec2))); ...
       diag(elements(bisec2,d1)),newNodes(bisec2,2),newNodes(bisec2,1);...
       newNodes(bisec2,1),newNodes(bisec2,2),elements(bisec2,d2)];

d1=id1(max_edge(bisec22));%mae edge 对边点
d2=3;%两个有new node边的夹角的点
d3=1+2+3-d1-d2;%另外那个点
newElements([idx(bisec22),1+idx(bisec22),2+idx(bisec22)],:) ...
    = [diag(elements(bisec22,d1)),diag(elements(bisec22,d3)),diag(newNodes(bisec22,max_edge(bisec22))); ...
       diag(elements(bisec22,d1)),newNodes(bisec22,2),newNodes(bisec22,3);...
       newNodes(bisec22,3),newNodes(bisec22,2),elements(bisec22,d2)]; 

d1=id1(max_edge(bisec23));%mae edge 对边点
d2=1;%两个有new node边的夹角的点
d3=1+2+3-d1-d2;%另外那个点
newElements([idx(bisec23),1+idx(bisec23),2+idx(bisec23)],:) ...
    = [diag(elements(bisec23,d1)),diag(elements(bisec23,d3)),diag(newNodes(bisec23,max_edge(bisec23))); ...
       diag(elements(bisec23,d1)),newNodes(bisec23,1),newNodes(bisec23,3);...
       newNodes(bisec23,3),newNodes(bisec23,1),elements(bisec23,d2)];

d1=id1(max_edge(bisec3));%mae edge 对边点
e1=d1;e2=d1;

e1(max_edge(bisec3)==1)=2;
e2(max_edge(bisec3)==1)=3;

e1(max_edge(bisec3)==2)=1;
e2(max_edge(bisec3)==2)=3;

e1(max_edge(bisec3)==3)=2;
e2(max_edge(bisec3)==3)=1;

d2=d1;d3=d1;
d2(d1==1)=2;
d3(d1==1)=3;

d2(d1==2)=3;
d3(d1==2)=1;

d2(d1==3)=2;
d3(d1==3)=1;
newElements([idx(bisec3),1+idx(bisec3),2+idx(bisec3),3+idx(bisec3)],:) ...
    = [diag(newNodes(bisec3,e1)),diag(newNodes(bisec3,max_edge(bisec3))),diag(elements(bisec3,d1)); ...
       diag(newNodes(bisec3,e2)),diag(elements(bisec3,d1)),diag(newNodes(bisec3,max_edge(bisec3)));...
       diag(newNodes(bisec3,e1)),diag(newNodes(bisec3,max_edge(bisec3))),diag(elements(bisec3,d2));...
       diag(newNodes(bisec3,e2)),diag(newNodes(bisec3,max_edge(bisec3))),diag(elements(bisec3,d3))];
end
