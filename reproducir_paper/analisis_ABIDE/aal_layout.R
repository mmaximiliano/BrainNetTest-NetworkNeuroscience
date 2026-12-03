## aal_layout.R -- approximate 2D anatomical coordinates of the 116 AAL regions and the
## head drawing of Figure real_data (taken from replication/analisis_816_sujetos.R).
## Requires `regions` (the 116 AAL names in atlas order).
coords2d <- matrix(
  c(
    -38.9,  -7.0,  # Precentral_L
     41.0,  -9.7,  # Precentral_R
    -18.9,  33.4,  # Frontal_Sup_L
     21.6,  29.8,  # Frontal_Sup_R
    -16.9,  46.3,  # Frontal_Sup_Orb_L
     18.3,  46.7,  # Frontal_Sup_Orb_R
    -33.8,  31.4,  # Frontal_Mid_L
     37.4,  31.6,  # Frontal_Mid_R
    -30.9,  49.1,  # Frontal_Mid_Orb_L
     32.8,  51.2,  # Frontal_Mid_Orb_R
    -48.8,  11.5,  # Frontal_Inf_Oper_L
     50.1,  13.7,  # Frontal_Inf_Oper_R
    -45.9,  28.7,  # Frontal_Inf_Tri_L
     50.1,  28.8,  # Frontal_Inf_Tri_R
    -36.5,  29.6,  # Frontal_Inf_Orb_L
     41.2,  31.2,  # Frontal_Inf_Orb_R
    -47.4,  -9.7,  # Rolandic_Oper_L
     52.3,  -7.7,  # Rolandic_Oper_R
     -5.6,   3.5,  # Supp_Motor_Area_L
      8.1,  -1.2,  # Supp_Motor_Area_R
     -7.9,  14.3,  # Olfactory_L
      9.6,  15.0,  # Olfactory_R
     -5.1,  47.9,  # Frontal_Sup_Medial_L
      8.6,  49.6,  # Frontal_Sup_Medial_R
     -5.4,  52.5,  # Frontal_Med_Orb_L
      7.8,  50.4,  # Frontal_Med_Orb_R
     -5.4,  35.5,  # Rectus_L
      7.9,  34.5,  # Rectus_R
    -35.4,   5.5,  # Insula_L
     38.7,   5.1,  # Insula_R
     -4.2,  34.2,  # Cingulum_Ant_L
      8.1,  35.6,  # Cingulum_Ant_R
     -5.8, -16.0,  # Cingulum_Mid_L
      7.6, -10.2,  # Cingulum_Mid_R
     -5.1, -44.3,  # Cingulum_Post_L
      6.9, -42.9,  # Cingulum_Post_R
    -25.4, -21.8,  # Hippocampus_L
     28.9, -21.0,  # Hippocampus_R
    -21.4, -17.3,  # ParaHippocampal_L
     25.1, -16.3,  # ParaHippocampal_R
    -23.6,  -1.8,  # Amygdala_L
     27.2,  -0.6,  # Amygdala_R
     -7.7, -79.7,  # Calcarine_L
     15.7, -74.3,  # Calcarine_R
     -6.3, -81.1,  # Cuneus_L
     13.1, -80.4,  # Cuneus_R
    -14.8, -68.7,  # Lingual_L
     15.9, -68.2,  # Lingual_R
    -16.7, -85.7,  # Occipital_Sup_L
     23.9, -82.2,  # Occipital_Sup_R
    -32.6, -82.0,  # Occipital_Mid_L
     37.1, -80.9,  # Occipital_Mid_R
    -36.5, -79.7,  # Occipital_Inf_L
     37.8, -83.3,  # Occipital_Inf_R
    -31.4, -41.1,  # Fusiform_L
     33.6, -40.0,  # Fusiform_R
    -42.9, -23.8,  # Postcentral_L
     41.1, -26.8,  # Postcentral_R
    -23.7, -60.9,  # Parietal_Sup_L
     25.9, -60.5,  # Parietal_Sup_R
    -43.2, -46.9,  # Parietal_Inf_L
     46.2, -47.6,  # Parietal_Inf_R
    -56.2, -34.8,  # SupraMarginal_L
     57.2, -32.7,  # SupraMarginal_R
    -44.4, -62.1,  # Angular_L
     45.3, -61.2,  # Angular_R
     -7.5, -57.3,  # Precuneus_L
      9.6, -57.3,  # Precuneus_R
     -7.9, -26.7,  # Paracentral_Lobule_L
      7.1, -33.1,  # Paracentral_Lobule_R
    -11.8,   9.6,  # Caudate_L
     14.5,  11.0,  # Caudate_R
    -24.3,   2.6,  # Putamen_L
     27.6,   3.6,  # Putamen_R
    -18.0,  -1.3,  # Pallidum_L
     20.9,  -1.0,  # Pallidum_R
    -11.3, -18.8,  # Thalamus_L
     12.6, -18.8,  # Thalamus_R
    -42.1, -20.1,  # Heschl_L
     45.7, -18.1,  # Heschl_R
    -53.4, -22.2,  # Temporal_Sup_L
     57.8, -23.0,  # Temporal_Sup_R
    -40.2,  13.8,  # Temporal_Pole_Sup_L
     47.8,  13.5,  # Temporal_Pole_Sup_R
    -55.8, -35.1,  # Temporal_Mid_L
     57.2, -38.5,  # Temporal_Mid_R
    -36.5,  13.3,  # Temporal_Pole_Mid_L
     44.0,  13.3,  # Temporal_Pole_Mid_R
    -50.1, -29.2,  # Temporal_Inf_L
     53.4, -32.2,  # Temporal_Inf_R
    -35.3, -68.1,  # Cerebelum_Crus1_L
     38.2, -68.3,  # Cerebelum_Crus1_R
    -27.8, -74.5,  # Cerebelum_Crus2_L
     32.5, -70.6,  # Cerebelum_Crus2_R
     -8.5, -38.3,  # Cerebelum_3_L
     13.3, -35.5,  # Cerebelum_3_R
    -14.6, -44.5,  # Cerebelum_4_5_L
     18.2, -44.0,  # Cerebelum_4_5_R
    -22.8, -60.2,  # Cerebelum_6_L
     25.6, -59.6,  # Cerebelum_6_R
    -31.4, -61.5,  # Cerebelum_7b_L
     33.8, -64.4,  # Cerebelum_7b_R
    -25.3, -55.7,  # Cerebelum_8_L
     25.9, -57.5,  # Cerebelum_8_R
    -10.3, -50.2,  # Cerebelum_9_L
     10.1, -50.8,  # Cerebelum_9_R
    -21.8, -34.9,  # Cerebelum_10_L 
     26.8, -35.1,  # Cerebelum_10_R  
      1.4, -40.3,  # Vermis_1_2
      2.1, -41.4,  # Vermis_3
      1.8, -53.5,  # Vermis_4_5
      1.8, -68.5,  # Vermis_6
      1.8, -73.0,  # Vermis_7
      1.8, -65.5,  # Vermis_8
      1.7, -56.5,  # Vermis_9
      1.0, -47.4   # Vermis_10
  ),
  ncol = 2,
  byrow = TRUE,
  dimnames = list(
    regions,
    c("x", "y")
  )
)


plot_head_degree <- function(graph, layout, edge_p = NULL, node_scale = 40) {
  plot(NA, xlim = c(-85, 85), ylim = c(-105, 85), asp = 1,
       axes = FALSE, xlab = "", ylab = "")

  angle <- seq(0, 2 * pi, length.out = 500)
  polygon(0 + 68 * cos(angle), -17 + 80 * sin(angle),
          col = "gray97", border = "gray30", lwd = 2)
  lines(c(-8, 0, 8), c(61, 78, 61), col = "gray30", lwd = 2)      # nose
  ear <- seq(pi / 2, 3 * pi / 2, length.out = 100)
  lines(-68 + 10 * cos(ear), -17 + 18 * sin(ear), col = "gray30", lwd = 2)
  ear <- seq(-pi / 2, pi / 2, length.out = 100)
  lines( 68 + 10 * cos(ear), -17 + 18 * sin(ear), col = "gray30", lwd = 2)

  ## Edge width from this graph's own marginal p-values, so the two panels
  ## are scaled independently.
  if (ecount(graph) > 0 && !is.null(edge_p)) {
    width <- 0.35 * -log10(pmax(edge_p, .Machine$double.xmin)) / 6
  } else {
    width <- 0.5
  }

  plot(graph, layout = layout, rescale = FALSE, add = TRUE,
       vertex.size  = node_scale * (4 + 1.2 * degree(graph)),
       vertex.color = "red", vertex.frame.color = "red",
       vertex.label = "", edge.width = width,
       edge.color = grDevices::adjustcolor("gray30", alpha.f = 0.35))
}

