function [x_list, y_list, z_list] = FibonacciBall(N_list)

x_list = 0;
y_list = 0;
z_list = 0;
r=0;

for N=N_list
    if r==0
        r=1;
    elseif r<0
        r=-(r-1);
    elseif r>0
        r=-(r+1);
    end
    [x,y,z] = FibonacciSphere(N);
    x_list = [x_list; r.*x]; y_list = [y_list; r.*y]; z_list = [z_list; r.*z];
end

end

function [x,y,z] = FibonacciSphere(N)
i = (-N:N)';
phi = asin(2*i/(2*N + 1));
theta = 4*pi*i/(1 + sqrt(5));
x = cos(phi).*cos(theta);
y = cos(phi).*sin(theta);
z = sin(phi);
end