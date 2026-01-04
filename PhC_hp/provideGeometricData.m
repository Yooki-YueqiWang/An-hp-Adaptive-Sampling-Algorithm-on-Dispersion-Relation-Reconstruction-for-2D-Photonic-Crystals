function [edge2nodes,element2edges,varargout] ...
             = provideGeometricData(elements,varargin)

%provideGeometricData: returns geometric data for finite element mesh
%
%Usage:
%
%[edges2nodes,element2edges,dirichlet2edges,neumann2edges] ...
%    = provideGeometricData(elements,dirichlet,neumann)

%
%    provideGeometricData expects as input a finite element mesh described
%    by the fields elements, dirichlet, and neumann. The
%    function chooses a numbering of the edges and then return this numbering
%    related to nodes, edges, and the boundary conditions.
%
%    edges2nodes(k) returns the indices of the two nodes of the k-th edge.
%    element2edges(j,k) provides the edge number of the edge between the two 
%    nodes elements(j,k) and elements(j,k+1). dirichlet2edges(k) provides
%    the number of the k-th Dirichlet edge given by dirichlet(k,:). The same
%    applies for neumann2edges



nE = size(elements,1);
nB = nargin-1;
%*** Node vectors of all edges (interior edges appear twice) 
I = elements(:);
J = reshape(elements(:,[2,3,1]),3*nE,1);

II=[I,J];
[~,d]=unique(II,"rows");
d1=1:size(II,1);
isB = ismember(d1,d);
d2 = d1(~isB);
II(d2,:)=[II(d2,2),II(d2,1)];
I=II(:,1);J=II(:,2);
%*** Symmetrize I and J (so far boundary edges appear only once)
pointer = [1,3*nE,zeros(1,nB)];
for j = 1:nB
    boundary = varargin{j};
    if ~isempty(boundary)
%         isB = ismember(I, boundary(:));
%         I = I(~isB);
%         isB = ismember(J, boundary(:));
%         J= J(~isB);;boundary(:,1);boundary(:,2)
id1=ismember(boundary,[I,J],'rows');
I = [I;boundary(~id1,1)];
J = [J;boundary(~id1,2)];
id2=ismember([boundary(:,2),boundary(:,1)],[I,J],'rows');
I = [I;boundary(~id2,2)];
J = [J;boundary(~id2,1)];        
    end
    pointer(j+2) = pointer(j+1) + size(boundary,1);
end
%*** Create numbering of edges
idxIJ = find(I < J);
edgeNumber = zeros(length(I),1);
edgeNumber(idxIJ) = 1:length(idxIJ);
idxJI = find(I > J);
number2edges = sparse(I(idxIJ),J(idxIJ),1:length(idxIJ));
[foo{1:2},numberingIJ] = find( number2edges );
[foo{1:2},idxJI2IJ] = find( sparse(J(idxJI),I(idxJI),idxJI) );
edgeNumber(idxJI2IJ) = numberingIJ;
%*** Provide element2edges and edge2nodes
element2edges = reshape(edgeNumber(1:3*nE),nE,3);
edge2nodes = [I(idxIJ),J(idxIJ)];
%*** Provide boundary2edges
for j = 1:nB
    varargout{j} = edgeNumber(pointer(j+1)+1:pointer(j+2));
end
