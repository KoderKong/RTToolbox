function varargout = qrnully(a,DeltaD,varargin)
isf = cellfun(@(arg) isa(arg,'function_handle'),varargin);
if sum(isf) > 1
    error('Supply no more than one function handle.')
end
[a,xa] = cmpa(a);
[Astar,szQ,xQu,xr] = makecoeff(a*xa',DeltaD);
Z = makebasis(Astar,szQ,xQu,varargin{isf});
y = makeinit(Z,szQ);
[Qu,Qv,Id,xQv,xId] = makeoptim(Z,y,xQu,varargin{~isf});
r = Qu'*a*cmpvs(xQu',xa,xr);
switch nargout
    case {0,1}
        varargout = {r*xr'};
    case 2
        varargout = {Qv*xQv',r*xr'};
    case 3
        varargout = {Qu*xQu',Qv*xQv',r*xr'};
    case 4
        varargout = {Qu*xQu',Qv*xQv',r*xr',Id*xId'};
end

function [Astar,szQ,xQu,xr] = makecoeff(a,DeltaD)
[M,one,N,~] = size(a);
assert(one == 1)
h = index(DeltaD);
i = index(a);
hi = [h i];
k = index(numel(hi));
[n,o,h1,k1] = index(4);
NNN = repmat(N,1,numel(hi));
NN = repmat(N,1,numel(h));
type = class(entry(a));
xQu = ex(NN,h,~h1);
xr = ex(NNN,~k,k1);
A = kdelta(M,~n,o,type)*(a*(xQu*(vsigma(NNN,~hi,k,type)*xr))) ...
    -a*(xQu*(vsigma([M NNN],~[n hi],[o k],type)*xr));
assert(isequal(index(A),[~n o ~h1 k1]))
A = permute(A,[~n ~h1 o k1]);
szQ = size(A,[1 3:4]);
Astar = reshape(entry(A),prod(szQ),[])';

function Z = makebasis(Astar,szQ,xQu,fun)
if nargin < 4
    [Z,q] = null(Astar);
    Z(q,:) = Z;
else
    Z = fun(sparse(Astar));
end
L = size(Z,2); % rank
Z = reshape(sparse1(Z),[szQ L]);
kk = index(xQu);
u = index;
Z = tensor(Z,kk(end),~u);

function y = makeinit(Z,szQ)
M = szQ(1);
N = prod(szQ);
Z = reshape(entry(Z),N,[]);
Qend = reshape(speye(M,M),[],1);
ell = (N-M*M+1:N)';
y = Z(ell,:)\Qend;

function [Qu,Qv,Id,xQv,xId] = makeoptim(Z,y,xQu,varargin)
[~,j] = deal(~index(Z));
numy = numel(y);
Qu = Z*tensor(reshape(y,1,1,numy),j);
[Qv,Id,vs,xQv,xId] = unitaryinv(Qu,xQu);
options = optimoptions('fminunc', ...
    'Algorithm','quasi-newton', ...
    'SpecifyObjectiveGradient',true);
options = optimoptions(options,varargin{:});
if options.MaxIterations > 0
    assert(isreal(Z) && isreal(y))
    Z0 = entry(Z(:,:,end,:));
    M = size(Z,1);
    Z0 = tensor(reshape(Z0,M,M,numy),~j);
    yQ = sparse([y; entry(Qv(:))]);
    yQ = fminunc(@(yQ) qrssefg(Z,Z0,yQ,Id,vs),yQ,options);
    y = sparse1(yQ(1:numy));
    Qv(:) = yQ(numy+1:end);
    Qu = Z*tensor(reshape(y,1,1,numy),j);
end

function [a,xa] = cmpa(a)
a = simplify(a,'argdeg');
j = index(a);
szj = size(a,j);
xa = ex(szj,~j,index);
a = a*xa;

function [vs,xC] = cmpvs(xA,xB,xC)
noti = index(xA);
noti(end) = [];
szi = size(xA,noti);
notj = index(xB);
notj(end) = [];
szj = size(xB,notj);
szk = [szi szj];
if nargin < 3
    k = index(numel(noti)+numel(notj));
    xC = ex(szk,~k,index);
else
    k = ~index(xC);
    k(end) = [];
end
vs = vsigma(szk,[noti notj],k);
vs = xA'*(xB'*(vs*xC));

function [x,i,j] = ex(dims,i,j)
assert(isrow(dims) && all(diff(dims) >= 0))
degree = numel(dims);
assert(numel(i) == degree && isscalar(j))
N = prod(dims);
li = (1:N)';
if degree > 1
    subs = cell(1,degree);
    [subs{:}] = ind2sub(dims,li);
    subs = num2cell(sort([subs{:}],2),1);
    lj = sub2ind(dims,subs{:});
    k = find(li == lj);
    dim1 = numel(k);
    x = sparse1(sparse(li(k),1:dim1,1,N,dim1));
    x = reshape(x,[1 1 dims dim1]);
else
    x = sparse1(sparse(li,li,1,N,N));
    x = reshape(x,[1 1 dims dims]);
end
x = tensor(x,i,j);

function [Qv,Id,vs,xQv,xId] = unitaryinv(Qu,xQu)
M = size(Qu,1);
N = size(xQu,3);
DeltaD = degree(xQu)-1;
szh = repmat(N,1,DeltaD);
h = index(DeltaD);
xQv = ex(szh,~h,index);
[vs,xId] = cmpvs(xQv,xQu');
assert(isequal(degree(vs),3))
[~,~,k] = index(vs);
szk = size(xId,k);
eId = sparse1([],[],[M M szk],0);
eId(:,:,end) = speye(M,M);
Id = tensor(eId,k);
warning off
Qv = Id/(Qu'*vs);
warning on

function [sse,gsse,yQ] = qrssefg(Z,Z0,yQ,Id,vs)
[Ev,Eu,Qv,Qu,Qu0] = errfun(Z,yQ,Id,vs);
sse = full(entry(Ev(:)'*Ev(:)));
sse = sse+full(Eu(:)'*Eu(:));
if nargout > 1
    [~,j] = deal(~index(Z));
    Gvu = 2*dot(Ev*vs',Qv*Z');
    Guu = 4*dot(Eu*Qu0',Z0');
    assert(isequal(index(Gvu),index(Guu),j))
    Gvv = 2*(Ev*vs'*Qu);
    gsse = sparse(entry(Gvu(:)+Guu(:)));
    gsse = [gsse; sparse(entry(Gvv(:)))];
end

function [Ev,Eu,Qv,Qu,Qu0] = errfun(Z,yQ,Id,vs)
szZ = size(Z);
y = yQ(1:szZ(end));
ij = index(Z);
y = reshape(sparse1(y),1,1,numel(y));
Qu = Z*tensor(y,~ij(end));
szQ = size(Qu);
Qv = sparse1(yQ(numel(y)+1:end));
[h,i,~] = deal(~index(vs));
assert(isequal(i,~index(Qu)))
Qv = tensor(reshape(Qv,szQ),h);
Ev = Qv*Qu'*vs-Id;
k = index(Id);
assert(isequal(index(Ev),k))
Qu0 = entry(Qu(:,:,end));
I = speye(szQ(2));
Eu = Qu0'*Qu0-I;

function c = dot(A,B)
if isa(A,'tensor')
    A = tensor(conj(entry(A)),~index(A));
else
    A = conj(A);
end
assert(isa(B,'tensor'))
c = sum(A.*B,1:2);
