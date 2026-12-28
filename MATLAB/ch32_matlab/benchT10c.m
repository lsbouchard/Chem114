d=station114('T10');
v=d.v; q=mean(v(:).^2); z=v(1:end-1,:).*v(2:end,:);
disp([q q+2*mean(z(:))]/(2*d.dt))
