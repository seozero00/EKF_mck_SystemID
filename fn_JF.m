%% partial_f/partial_X : Jacobian of system eq
function F = fn_JF(x_,T)
x1 = x_(1);
x2 = x_(2);
x3 = x_(3);
x4 = x_(4);

F = [
    1 T 0 0;
    -x4*T (1-x3*T) -x2*T -x1*T;
    0 0 1 0;
    0 0 0 1
    ];