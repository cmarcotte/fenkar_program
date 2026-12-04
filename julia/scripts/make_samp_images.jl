using HDF5, FileIO, GLMakie, ProgressBars

function plot2D()

	dat = load("/media/data/core datasets/turbulent_rand_samp.h5")
	nfea = size(dat["fea"],2)
	
	with_theme(theme_latexfonts()) do
		fig = Figure(size=(1300,400))
		axs = [Axis3(fig[1,n], aspect = :data, xlabel = L"$t$ [s]", ylabel = L"$x$ [cm]", zlabel = L"$y$ [cm]") for n in range(1; stop=nfea)]
		cmaps = [:Oranges, :Purples, :Greens]
		labs = [L"$u$", L"$v$", L"$w$"]
		
		for n in range(1; stop=nfea)
			scatter!(	axs[n], 
								map(p->(p[1]/1000.0,p[2],p[3]), 
								eachrow(dat["pos"])), 
								color=dat["fea"][:,n], 
								markersize=2,
								colormap = cmaps[n],
								depthsorting = false, 
								colorrange = (0.0,1.0), 
								strokewidth = 0,
								transparency = true,
							)
			Colorbar(fig[2,n]; vertical = false, flipaxis = false, colorrange=(0,1), colormap=cmaps[n], label=labs[n])
		end
		save("/media/data/core datasets/turbulent_rand_samp.png", px_per_unit=4, fig)
	end
	return nothing
end

function plot2Dext()

	dat = load("/media/data/core datasets/turbulent_rand_samp_extended.h5")
	nfea = size(dat["fea"],2)
	
	with_theme(theme_latexfonts()) do
		fig = Figure(size=(1300,800))
		axs = [	[Axis3(fig[1,n], aspect = :data, xlabel = L"$t$ [s]", ylabel = L"$x$ [cm]", zlabel = L"$y$ [cm]") for n in range(1; stop=3)]..., 
						[Axis3(fig[2,n], aspect = :data, xlabel = L"$t$ [s]", ylabel = L"$x$ [cm]", zlabel = L"$y$ [cm]") for n in range(1; stop=3)]...	]
		cmaps = [:Oranges, :Purples, :Greens, :balance, :curl, :delta]
		labs = [L"$u$", L"$v$", L"$w$", L"$\dot{u}$", L"$\dot{v}$", L"$\dot{w}$"]
		
		for n in range(1; stop=3)
			scatter!(	axs[n], 
								map(p->(p[1]/1000.0,p[2],p[3]), 
								eachrow(dat["pos"])), 
								color=dat["fea"][:,n], 
								markersize=2,
								colormap = cmaps[n],
								depthsorting = false, 
								colorrange = (0.0,1.0), 
								strokewidth = 0,
								transparency = true,
							)
			Colorbar(fig[0,n]; vertical = false, flipaxis = true, colorrange=(0,1), colormap=cmaps[n], label=labs[n])
		end
		for n in range(4; stop=6)
			scatter!(	axs[n], 
								map(p->(p[1]/1000.0,p[2],p[3]), 
								eachrow(dat["pos"])), 
								color=dat["fea"][:,n], 
								markersize=2,
								colormap = cmaps[n],
								depthsorting = false, 
								colorrange = (-0.01,0.01), 
								strokewidth = 0,
								transparency = true,
							)
			Colorbar(fig[3,n-3]; vertical = false, flipaxis = false, colorrange=(-0.01,0.01), colormap=cmaps[n], label=labs[n])
		end
		save("/media/data/core datasets/turbulent_rand_samp_extended.png", px_per_unit=4, fig)
	end
	return nothing
end

function plot3D()
	
	dat = load("/media/data/core datasets/3d_state_rand_samp_data.h5")
	nfea = size(dat["fea"],2)
	
	t = 1
	tt = Observable(t)
	obs = hcat(dat["pos"], dat["fea"])
	ii = map(p->p[1]*0.5 ≈ Float64(tt[]), eachrow(obs))
	
	xs = Observable(obs[ii,2])
	ys = Observable(obs[ii,3])
	zs = Observable(obs[ii,4])
	us = Observable(obs[ii,5])
	vs = Observable(obs[ii,6])
	ws = Observable(obs[ii,7])
	
	on(tt) do t
		ii .= map(p->p[1]*0.5 ≈ Float64(t), eachrow(obs))
		xs[] = obs[ii,2]
		ys[] = obs[ii,3]
		zs[] = obs[ii,4]
		us[] = obs[ii,5]
		vs[] = obs[ii,6]
		ws[] = obs[ii,7]
	end
	
	with_theme(theme_latexfonts()) do
		fig = Figure(size=(1300,400))
		axs = [Axis3(fig[1,n], aspect = (1, 1, 0.25), xlabel = L"$x$ [cm]", ylabel = L"$y$ [cm]", zlabel = L"$z$ [cm]", viewmode=:fitzoom) for n in range(1; stop=nfea)]
		cmaps = [:Oranges, :Purples, :Greens]
		labs = [L"$u$", L"$v$", L"$w$"]
		
		scatter!(	axs[1], 
							zs, ys, xs, color=us, 
							markersize=2,
							colormap = cmaps[1],
							depthsorting = false, 
							colorrange = (0,1), 
							strokewidth = 0,
							transparency = true,
						)
		scatter!(	axs[2], 
							zs, ys, xs, color=vs, 
							markersize=2,
							colormap = cmaps[2],
							depthsorting = false, 
							colorrange = (0,1), 
							strokewidth = 0,
							transparency = true,
						)
		scatter!(	axs[3], 
						zs, ys, xs, color=ws, 
						markersize=2,
						colormap = cmaps[3],
						depthsorting = false, 
						colorrange = (0,1), 
						strokewidth = 0,
						transparency = true,
						)
		for n in 1:3
			Colorbar(fig[2,n]; vertical = false, flipaxis = false, colorrange=(0,1), colormap=cmaps[n], label=labs[n])
		end
		tit = Label(fig[0, :], text = L"$t = %$(tt[])$ [ms]", fontsize = 24)
	
		# Iterate through time
		record(fig, "/media/data/core datasets/3d_state_rand_samp_data.mkv", ProgressBar(1:1000); framerate=60) do n
			tt[] = n
			tit.text[] = L"$t = %$(tt[])$ [ms]"
		end
	end
	return nothing
end
	
plot3D()
