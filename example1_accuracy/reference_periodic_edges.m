function [values,bc] = reference_periodic_edges(p,q,guess,cfg,settings)
% Follow the two principal gap labels of the existing CAM reference.
L = pi*q/cfg.p(1);
labels = [p,q];
values = zeros(2,2); bc = strings(2,2);
opts = odeset('RelTol',settings.odeTol,'AbsTol',settings.odeTol, ...
    'MaxStep',settings.maxStep);
for gap = 1:2
    scale = sqrt(mean(guess(gap,:))*(cfg.epsilonMin+cfg.epsilonMax)/2);
    for side = 1:2
        initial = (2-side)*pi/2;
        target = (labels(gap)+(2-side))*pi/2;
        f = @(lambda) terminal(lambda,initial,scale)-target;
        width = 1e-7;
        lo = guess(gap,side)-width; hi = guess(gap,side)+width;
        left = f(lo); right = f(hi);
        while left*right>0 && width<1e-3
            width = 10*width;
            lo = guess(gap,side)-width; hi = guess(gap,side)+width;
            left = f(lo); right = f(hi);
        end
        values(gap,side) = fzero(f,[lo,hi],optimset('TolX',settings.rootTol,'Display','off'));
        names = 'DN';
        bc(gap,side) = string(names(3-side))+string(names(1+mod(labels(gap)+(2-side),2)));
    end
    assert(values(gap,1)<mean(guess(gap,:)) && ...
        mean(guess(gap,:))<values(gap,2),'Gap labels must bracket the predicted center.');
end

    function angle = terminal(lambda,initial,s)
        rhs = @(x,theta) s*cos(theta).^2+lambda/s ...
            *cfg.parent(cfg.p(1)*x,cfg.p(1)*(p/q)*x).*sin(theta).^2;
        breaks = unique([0:64:L,L]);
        phase = initial; turns = 0;
        for j = 1:numel(breaks)-1
            [~,theta] = ode113(rhs,breaks(j:j+1),phase,opts);
            cycles = floor(theta(end)/pi);
            phase = theta(end)-cycles*pi; turns = turns+cycles;
        end
        angle = turns*pi+phase;
    end
end
