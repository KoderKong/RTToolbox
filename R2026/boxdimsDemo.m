%%
% mex -R2018a -Drrlu spmex1.c
% mex -R2018a -Dbsx spmex1.c
mex -R2018a spmex1.c
%%
clear
format compact
a = boxdims(1,0.5,0.01);
disp(a)
%%
r = qr(a,2,'Display','off');
assert(degree(r) == degree(a)+2)
disp(r)
%%
[Qv,r] = qr(a,2,'Display','iter');
Qr = simplify(Qv*r); % 'mindeg'
assert(isequal(a,Qr(index(a))))
%%
[Qu,Qv,r] = qr(a,2,'Display','off');
Qr = simplify(Qv*r); % 'mindeg'
assert(isequal(a,Qr(index(a))))
[vs,~,k] = vsigma(Qu',a);
assert(isequal(r(k),Qu'*a*vs))
%%
r = simplify(r);
disp(r)
%%
k = index(r);
x3 = roots(r(end,1,k));
x = sort(x3,'descend') %#ok<NOPTS>
polyval(a,x,1)
%%
symx = sym('x',[3 1]);
rPi = polyval(r,symx,1);
aPi = polyval(a,symx,1);
simplify(rPi.'*diag([1 -2 100])- ...
    gbasis(aPi.','MonomialOrder','lex'))
%%
U = polyval(Qu',symx,1);
V = polyval(Qv,symx,1);
I = eye(3,3,'sym');
assert(isequal(simplify(V*U),I))
%%
tic
r = qr(a,2,@(A) null(A,'rational'));
toc
