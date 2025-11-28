function K = newtonSolver(f, t, y, h, A, c, K_guess)
    % Newton's method to solve for K
    tol = 1e-6;
    max_iter = 100;
    K = K_guess;
    for iter = 1:max_iter
        F = K - h * f(t + c*h, y + h * A * K);
        J = eye(length(K)) - h * A * jacobian(f, t + c*h, y + h * A * K);
        delta_K = J \ F;
        K = K - delta_K;
        if norm(delta_K) < tol
            break;
        end
    end
end
