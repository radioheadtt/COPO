make_figures <- function(run, units, summary, examples) {
    out <- file.path(run$run_dir, "plots")
    boundary_plots<-cell_plots<-list()
    tables <- file.path(run$run_dir, "tables")
    for (id in c("sparse-centers", "gaussian-em", "single-cell-first100", "single-cell-repeated")) {
        d <- summary[summary$study_id == id, , drop = FALSE]
        if (nrow(d)) 
            write.csv(d, file.path(tables, paste0(id, ".csv")), row.names = FALSE, na = "")
    }
    for (e in examples) {
        v <- readRDS(e$path)
        if (!v$study_id %in% c("paper-boundaries", "single-cell-first100")) 
            next
        f <- v$fits[["copo/1"]]
        U <- v$embeddings$dd$U
        if (is.null(f) || ncol(U) != 2L) 
            next
        lim <- lapply(1:2, function(j) {
            r <- range(U[, j])
            r + c(-1, 1) * 0.08 * diff(r)
        })
        xx <- seq(lim[[1]][1], lim[[1]][2], length.out = 160)
        yy <- seq(lim[[2]][1], lim[[2]][2], length.out = 160)
        grid <- as.matrix(expand.grid(xx, yy))
        steps <- if (v$study_id == "paper-boundaries") 
            0:min(3, f$iterations)
        else f$iterations
        points <- paths <- list()
        for (step in steps) {
            z <- f$history[[step + 1L]]
            shown <- match_display_labels(v$data$truth, z)
            panel <- paste0(if (step == 0) 
                "DD spectral"
            else paste("COPO step", step), "\nError ", sprintf("%.1f%%", 100 * score_partition(v$data$truth, 
                z)$matched_error))
            points[[length(points) + 1L]] <- data.frame(x = U[, 1], y = U[, 2], type = factor(shown, 
                levels = 1:2), wrong = shown != v$data$truth, panel = panel)
            if (step == 0) {
                centers <- v$fits[["dd_spectral/1"]]$centers
                scaled <- sweep(grid, 2, sqrt(v$embeddings$dd$values), "*")
                cost <- sapply(1:2, function(k) rowSums(sweep(scaled, 2, centers[k, ], "-")^2))
            }
            else cost <- copo_costs(grid, f$states[[step]]$parameters)
            lines <- contourLines(xx, yy, matrix(cost[, 1] - cost[, 2], length(xx)), levels = 0)
            for (j in seq_along(lines)) paths[[length(paths) + 1L]] <- data.frame(x = lines[[j]]$x, y = lines[[j]]$y, 
                piece = j, panel = panel)
        }
        d <- do.call(rbind, points)
        d$panel <- factor(d$panel, unique(d$panel))
        b <- collection_bind(paths)
        g <- ggplot2::ggplot(d, ggplot2::aes(x, y, colour = type)) + ggplot2::geom_point(size = 0.6, 
            alpha = 0.7) + ggplot2::geom_point(data = d[d$wrong, ], shape = 1, colour = "#222222", size = 0.9, 
            stroke = 0.3) + ggplot2::facet_wrap(~panel, nrow = 1) + ggplot2::scale_colour_manual(values = c("#0072B2", 
            "#D55E00")) + ggplot2::labs(x = expression(U[1]), y = expression(U[2])) + theme_jrssb() + 
            ggplot2::coord_equal()
        if (nrow(b)) 
            g <- g + ggplot2::geom_path(data = b, ggplot2::aes(x, y, group = piece), inherit.aes = FALSE, 
                linetype = "dashed", linewidth = 0.4)
        if(v$study_id=="paper-boundaries")boundary_plots[[v$setting_id]]<-g else cell_plots[[v$setting_id]]<-g
        jrssb_save(file.path(out, paste0(v$study_id, "-", v$setting_id, "-boundaries")), g, if (length(steps) > 
            1) 
            6.2
        else 3, 2.7)
    }

    save<-function(name,g,h=3.0)jrssb_save(file.path(out,name),g,6.2,h)
    line<-function(d,x,metric,label,facets=NULL,percent=TRUE)jrssb_line(d,x,metric,collection_xlab(x),label,percent=percent,facets=facets)
    data<-function(id)summary[summary$study_id==id,,drop=FALSE]
    if(length(boundary_plots))save('decision_boundaries',patchwork::wrap_plots(boundary_plots,ncol=1,guides='collect'),5.3)
    if(length(cell_plots))save('single_cell_minor_copo_contours',patchwork::wrap_plots(cell_plots,ncol=5,guides='collect'),3.6)
    d<-data('variance-rp');d<-d[d$sd_ratio%in%c(1,3)&!d$method%in%c('reg_projected_gmm','copo_svd'),]
    if(nrow(d))save('variance_rp_error_rates_ab',patchwork::wrap_plots(line(d,'delta','returned_error','Misclustering rate','sd_ratio'),line(d,'delta','completion_rate','Successful-fit fraction','sd_ratio'),ncol=1,guides='collect'),5)
    d<-data('spherical-sd')
    if(nrow(d))save('spherical_sd_ratio_comment9',line(d,'sd_ratio','returned_error','Misclustering rate','delta'))
    d<-data('unequal-sizes');d<-d[d$h==16&d$eta==1&d$method%in%c('kmeans','spectral','dd_spectral','copo','dd_gmm','hddc'),]
    if(nrow(d))save('r2c6_unequal_sizes',patchwork::wrap_plots(line(d,'minority_proportion','minority_recall','Minority recall'),line(d,'minority_proportion','returned_error','Misclustering rate'),guides='collect'))
    d<-data('single-cell-response')
    if(nrow(d)){
      ids<-c(paste0('cap-',c(100,200,300,400,500,1000,1500,2000,3000,5000)),'full');d$cap_index<-match(d$setting_id,ids)
      plots<-lapply(c('returned_error','ARI','macro_recall'),function(m)jrssb_line(d,'cap_index',m,'Per-type size cap',collection_metric_label(m),percent=m!='ARI',xbreaks=1:11,xlabels=c(sub('cap-','',ids[1:10]),'Full'))+ggplot2::guides(x=ggplot2::guide_axis(angle=45)))
      save('r2c6_single_cell_centered_metrics',patchwork::wrap_plots(plots,ncol=3,guides='collect'),2.6)
    }
    d<-data('gaussian-robustness');d<-d[d$p==2000&d$h==16&d$eta==1&!d$method%in%c('copo_svd','reg_projected_gmm','dd_gmm'),]
    if(nrow(d)){
      z<-d[grepl('misspecified',d$blocks)&d$K_true==4,];if(nrow(z))save('r2c7_misspecified_K',line(z,'K_fit','ARI','Adjusted Rand index','delta',FALSE))
      z<-d[grepl('larger',d$blocks),];if(nrow(z))save('r2c7_larger_K',line(z,'K_true','ARI','Adjusted Rand index','delta',FALSE))
    }
    d<-data('initialization');d<-d[d$initializer=='oracle'&d$method%in%c('copo','copo_stable','hard_em','soft_em'),]
    for(delta in c(4,8)){z<-d[d$delta==delta,];if(nrow(z))save(paste0('r3m5_init_oracle_delta',delta,'_error_only'),line(z,'corruption','returned_error','Misclustering rate','covariance'))}
    d<-data('figure2-highdim-original')
    if(nrow(d)){
      save('figure2_nongaussian',line(d[d$J<=240,],'J','returned_error','Misclustering rate','distribution'),4.8)
      save('r3m5_nongaussian_highdim',line(d,'p_over_n','returned_error','Misclustering rate','distribution')+ggplot2::scale_x_log10(),4.8)
    }
    d<-data('snr-phase');d<-d[d$method=='copo',]
    if(nrow(d))save('snr_phase_transition',patchwork::wrap_plots(collection_phase_panel(d,'returned_error','Misclustering',methods=FALSE),collection_phase_panel(d,'exact_recovery','Exact recovery',methods=FALSE),guides='collect'))
    d<-data('weak-fixed-p')
    if(nrow(d)){
      z<-d;z$returned_error_mean<-log(z$returned_error_mean)/log(log(z$n));z$returned_error_lower<-z$returned_error_upper<-NA_real_
      save('weak_signal_p1000_comment9',patchwork::wrap_plots(line(d,'n','returned_error','Misclustering rate'),line(z,'n','returned_error',expression(log(bar(h))/log(log(n))),percent=FALSE),guides='collect'))
    }
    d<-data('kernel-circles')
    if(nrow(d)){
      d$accuracy_mean<-1-d$returned_error_mean;d$accuracy_lower<-1-d$returned_error_upper;d$accuracy_upper<-1-d$returned_error_lower
      accuracy_plot<-line(d,'noise','accuracy','Clustering accuracy');save('primary_accuracy',accuracy_plot)
      ex<-Filter(function(e)e$study_id=='kernel-circles',examples)
      if(length(ex)){
        v<-readRDS(ex[[1]]$path);xy<-v$data$coordinates;rows<-list()
        for(m in c('truth','spectral','dd_spectral','copo','normalized_spectral')){
          z<-if(m=='truth')v$data$truth else v$fits[[paste0(m,'/1')]]$cluster
          shown<-if(m=='truth')as.character(z) else match_display_labels(v$data$truth,z)
          panel<-switch(m,truth='Truth',spectral='Gram + KM',dd_spectral='DD + KM',copo='COPO',normalized_spectral='Norm. spectral')
          rows[[m]]<-data.frame(x=xy[,1],y=xy[,2],group=factor(shown),wrong=shown!=v$data$truth,panel=panel)
        }
        z<-do.call(rbind,rows);z$panel<-factor(z$panel,unique(z$panel))
        assignments<-ggplot2::ggplot(z,ggplot2::aes(x,y,colour=group))+ggplot2::geom_point(size=.5,alpha=.7)+ggplot2::geom_point(data=z[z$wrong,],shape=1,colour='#222222',size=.8)+ggplot2::facet_wrap(~panel,nrow=1)+ggplot2::coord_equal()+ggplot2::scale_colour_manual(values=c('#0072B2','#E69F00'))+theme_jrssb()+ggplot2::labs(x='Coordinate 1',y='Coordinate 2')
        save('example_assignments',assignments,2.6)
        save('kernel_circles_r1',patchwork::wrap_plots(accuracy_plot,assignments,ncol=2,widths=c(.3,.7)),2.7)
      }
    }
    ip<-file.path(run$run_dir,'tables/iteration_summary.csv')
    if(file.exists(ip)&&file.info(ip)$size>1){
      it<-read.csv(ip);if(nrow(it)){
        it<-it[it$study_id=='initialization'&it$initializer=='dd20'&it$delta==4&it$covariance=='shape'&it$method%in%c('copo','copo_stable'),]
        if(nrow(it))save('r3m5_convergence_cdf',patchwork::wrap_plots(line(it[it$method=='copo_stable',],'iteration','stable_fraction','Stable-partition fraction'),line(it,'iteration','last_available_error','Current partition error'),guides='collect'))
      }
    }
}
