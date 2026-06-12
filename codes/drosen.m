function grad = drosen(x)

x1 = x(1);
x2 = x(2);

grad(1) = 400*(x2-x1^2)*x1 - 2*(1-x1);
grad(2) = 200*(x2-x1^2);

grad = grad';

end
