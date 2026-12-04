using Printf, ProgressBars, DelimitedFiles, GLMakie, LinearAlgebra, HDF5
include(joinpath(@__DIR__, "..", "src", "common.jl"))

function contours_3D()
	
	run = openRun(runFile(512, 512, 1))
	times = 1:min(512, nframes(run))
	shape = (512,512,length(times),3)
	
	x = zeros(Float32,shape...);
	dx= zeros(Float32,shape...);
		
	for t in ProgressBar(times)
		readFrame!(view(x,:,:,t,:), view(dx,:,:,t,:), run, t)
	end
	close(run)
	with_theme(theme_latexfonts()) do
		fig = Figure(size=(600,1200))
		ga = fig[1,1] = GridLayout()
		axs = Axis3(ga[1,1], aspect = (1,1,4), zlabel = L"$t$ [s]", xlabel = L"$x$ [cm]", ylabel = L"$y$ [cm]")
		labs = [L"$u$", L"$v$", L"$w$"]
		volume!(axs, x[:,:,:,1], algorithm = :iso, isorange = 0.5, isovalue = 0.75, colormap = :Oranges, colorrange = (0,1))
		#volume!(axs, dx[:,:,:,1], algorithm = :iso, isorange = 0.0001, isovalue = 0.00)
		#contour!(axs, dx[:,:,:,1], levels=[0.0], color=:black)
		#contour!(axs, dv, levels=[0.0], linewidth=2, color=:purple)
		#contour!(axs, dw, levels=[0.0], linestyle=:dash, color=:green)
		#Colorbar(ga[1,:,Right()]; vertical = true, flipaxis = false, colorrange=(0,1), colormap=:Oranges, label=labs[1])
		hidedecorations!(axs, label=false)
		save("/media/data/core datasets/turbulent_rand_samp_extruded.png", px_per_unit=4, fig)
	end
	return nothing
end
	
function main()

	shape = (512,512,1,3)
	run = openRun(runFile(shape[1], shape[2], shape[3]))
	times = 1:nframes(run)
	
	x = rand(Float32,shape...);
	dx= rand(Float32,shape...);
	u  = Observable( x[:,:,1,1])
	du = Observable(dx[:,:,1,1])
	dv = Observable(dx[:,:,1,2])
	dw = Observable(dx[:,:,1,3])
	
	tt = Observable(1)
	
	on(tt) do t
		readFrame!(x, dx, run, t)
		 u[] =  x[:,:,1,1]
		du[] = dx[:,:,1,1]
		dv[] = dx[:,:,1,2]
		dw[] = dx[:,:,1,3]
	end
	
	with_theme(theme_latexfonts()) do
		fig = Figure()
		ga = fig[1,1] = GridLayout()
		axs = Axis(ga[1,1], aspect = DataAspect())
		labs = [L"$u$", L"$v$", L"$w$"]
		tit = Label(ga[1,1,Top()], text = L"$t = %$(tt[])$ [ms]", fontsize = 24)
		heatmap!(axs,  u, colormap = :Oranges, colorrange = (0,1))
		contour!(axs, du, levels=[0.0], linewidth=3, color=:black)
		contour!(axs, dv, levels=[0.0], linewidth=2, color=:purple)
		contour!(axs, dw, levels=[0.0], linestyle=:dash, color=:green)
		Colorbar(ga[1,:,Left()]; vertical = true, flipaxis = true, colorrange=(0,1), colormap=:Oranges, label=labs[1])
		hidedecorations!(axs)
		# Iterate through time
		record(fig, "/media/data/core datasets/2d_contours.mkv", ProgressBar(times); framerate=60) do n
			tt[] = n
			tit.text[] = L"$t = %$(run.t[tt[]])$ [ms]"
		end
	end
	close(run)
	return nothing
end
	
	
function vecField3D()

	shape = (512,512,1,3)
	run = openRun(runFile(shape[1], shape[2], shape[3]))
	times = 1:nframes(run)
	
	x  = rand(Float32,shape...);
	u  = Observable( x[:,:,1,1][:])
	v  = Observable( x[:,:,1,2][:])
	w  = Observable( x[:,:,1,3][:])
	dx = rand(Float32,shape...);
	du = Observable(dx[:,:,1,1][:])
	dv = Observable(dx[:,:,1,2][:])
	dw = Observable(dx[:,:,1,3][:])
	cl = Observable(sum(abs2, dx; dims=(3,4))[:])
	tt = Observable(1)
	
	on(tt) do t
		readFrame!(x, dx, run, t)
		 u[] =  x[:,:,1,1][:]
		 v[] =  x[:,:,1,2][:]
		 w[] =  x[:,:,1,3][:]
		du[] = dx[:,:,1,1][:]
		dv[] = dx[:,:,1,2][:]
		dw[] = dx[:,:,1,3][:]
		cl[] = sum(abs2, dx; dims=(3,4))[:]
	end
	
	labs = [L"$u$", L"$v$", L"$w$"]
	
	with_theme(theme_latexfonts()) do
		fig = Figure(size=(1200,800))
		ga = fig[1,1] = GridLayout()
		axs = Axis3(ga[1,1], xlabel=labs[1], ylabel=labs[2], zlabel=labs[3])

		tit = Label(ga[1,1,Top()], text = L"$t = %$(tt[])$ [ms]", fontsize = 24)
		arrows!(axs,
						  u,  v,  w,
						 du, dv, dw, 
						lengthscale=1e-2, arrowsize=1e-2,
						arrowcolor = cl, 
						linecolor = cl,
						)
		Colorbar(ga[1,:,Right()]; vertical = true, flipaxis = false, colorrange=(0,1), colormap=:viridis, label=labs[1])
		
		# Iterate through time
		record(fig, "/media/data/core datasets/3d_vect.mkv", ProgressBar(times); framerate=10) do n
			tt[] = n
			tit.text[] = L"$t = %$(run.t[tt[]])$ [ms]"
		end
	end
	close(run)
	return nothing
end
	
	
		
		
