%% f(X):Nonlinear system eqn
function f = fn_fx(xp,T,u)
m = 1;
x1 = xp(1);
x2 = xp(2);
c  = xp(3);
k  = xp(4);
%% continuous system
xdot = [x2; (-k*x1 -c*x2 + u)/m; 0; 0];
%% discrete system
f = xp + xdot*T;