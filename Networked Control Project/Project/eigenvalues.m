function eigenvalues(A, method)

if strcmp(method, 'continuos')
    Continuous_eigenvalues = eig(A);
    spectral_abscissa = max(real(Continuous_eigenvalues));
    if spectral_abscissa < 0
        disp('The continuous-time system is open-loop asymptotically stable.');
    else
        disp('The continuous-time system is NOT open-loop asymptotically stable.');
    end
elseif strcmp(method, 'discrete')
    Discrete_eigenvalues = eig(A);
    spectral_radius = max(abs(Discrete_eigenvalues));
    if spectral_radius < 1
        disp('The discrete-time system is open-loop asymptotically stable.');
    else
        disp('The discrete-time system is NOT open-loop asymptotically stable.');
    end
else 
    disp('Method in eigenvalues function is wrong')
end


