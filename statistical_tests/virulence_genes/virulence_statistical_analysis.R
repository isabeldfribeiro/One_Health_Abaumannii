#Importing libraries
library(openxlsx)
library(rstatix)

#Calling table
vir <- read.csv("statistical_input_virulence.csv)

#Number of genomes per group
total <- c(Environment=209, Animal=83, Hospital=118, Human=684)

#Separate only genes
genes_df <- vir[, -1]

#Store results
result_fisher <- data.frame()

#Counter of comparisons performed
comparison_counter <- 0

#Humans vs. Other Groups
comparisons <- list(c("Human", "Environment"),c("Human", "Animal"),
                    c("Human", "Hospital"))


#Loop by gene
for (gene in names(genes_df)) {
  
  #Gene presence by group
  presence <- setNames(vir[[gene]], vir$Group)
  
  #Gene absence by group
  absence <- total[names(presence)] - presence
  
  #Complete presence/absence table
  count_table <- rbind(presence, absence)
  rownames(count_table) <- c("Presence", "Absence")
  colnames(count_table) <- names(presence)
  
  #Comparisons: Humans vs. Other Groups
  for (comp in comparisons) {
    group1 <- comp[1]
    group2 <- comp[2]
    
    pres1 <- presence[group1]
    pres2 <- presence[group2]
    aus1  <- absence[group1]
    aus2  <- absence[group2]
    
    #Condition 1: one or both groups do not have any genome with the gene
    without_presence <- (pres1 == 0) || (pres2 == 0)
    
    #Condition 2: gene present in 100% of the genomes of one or both groups
    present_in_both <- (aus1 == 0) || (aus2 == 0)
    
    #If any of the conditions is true, skip this comparison
    if (without_presence || present_in_both) {
      next
    }
    
    #Contingency table
    tab <- count_table[, c(group2, group1)]
    
    #Fisher
    ft <- fisher.test(tab)
    
    #Save result
    result_fisher <- rbind(
      result_fisher,
      data.frame(
        Gene = gene,
        Group1 = group1,
        Group2 = group2,
        Odds_Ratio = unname(ft$estimate),
        IC95_inf = ft$conf.int[1],
        IC95_sup = ft$conf.int[2],
        P_value = ft$p.value
      )
    )
    
   #Accounts for the comparison performed
    comparison_counter <- comparison_counter + 1
  }
}

#FDR Correction
result_fisher$P_adj <- p.adjust(result_fisher$P_value, method = "fdr")

#Message with the total number of comparisons performed
cat("Total comparisons performed:", comparison_counter, "\n")

#FCR-adjusted confidence interval
alpha <- 0.05
result_fisher$Significant <- result_fisher$P_adj < alpha

m <- comparison_counter                      
R <- sum(result_fisher$Significant)         
conf_adj <- if (R > 0) 1 - (R * alpha / m) else 1 - alpha

result_fisher$Conf_level_adj <- conf_adj
result_fisher$IC_adj_inf <- NA_real_
result_fisher$IC_adj_sup <- NA_real_

#Calculate adjusted CI
for (i in seq_len(nrow(result_fisher))) {
  gene   <- result_fisher$Gene[i]
  group1 <- result_fisher$Group1[i]
  group2 <- result_fisher$Group2[i]
  
  presence <- setNames(vir[[gene]], vir$Group)
  absence  <- total[names(presence)] - presence
  
  tab <- rbind(Presence = presence[c(group2, group1)],
               Absence  = absence[c(group2, group1)])
  
  ft_adj <- fisher.test(tab, conf.level = conf_adj)
  result_fisher$IC_adj_inf[i] <- ft_adj$conf.int[1]
  result_fisher$IC_adj_sup[i] <- ft_adj$conf.int[2]
}
result_fisher <- result_fisher[, c("Gene", "Group1", "Group2", "Odds_Ratio",
                                   "IC95_inf", "IC95_sup",
                                   "Conf_level_adj", "IC_adj_inf", "IC_adj_sup",
                                   "P_value", "P_adj", "Significant")]
                                   
#Saving result file
write.csv(
  result_fisher,
  "virulence_results_fisher_test.csv",
  row.names = FALSE
)

