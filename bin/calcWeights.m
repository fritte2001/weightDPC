function w = calcWeights(up,yp,param)
    Hu = haenkel(param.udata,param.l,param.nu);
    Hup = Hu(1:param.p,:);
    Hy = haenkel(param.ydata,param.l,param.ny);
    Hyp = Hy(1:param.p,:);
    Hp = [Hup;Hyp];
    
    w = zeros(param.NrCol,1);

    for i = 1: size(Hu,2)
        w(i) = norm([up;yp]-Hp(:,i));
    end
    w = (param.LambdaWeight*w/norm(w) + param.gWeight*ones(param.NrCol,1));
end