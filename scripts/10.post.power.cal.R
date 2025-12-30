alpha <- 0.05
Z_crit <- qnorm(1 - alpha/2)    # 临界值约为1.96

power_logistic <- function(N_case, N_control, OR, p_control) {
  # 计算病例组中的暴露率
  p_case <- (OR * p_control) / ( (1 - p_control) + OR * p_control )
  # 计算ln(OR)的方差（对照组项可忽略时）
  var_logOR <- 1/(N_case * p_case * (1 - p_case)) + 1/(N_control * p_control * (1 - p_control))
  SE_logOR  <- sqrt(var_logOR)
  # 计算统计量非中央参数d
  d <- log(OR) / SE_logOR
  # 计算功效：P(|Z| > Z_crit)
  power <- pnorm(d - Z_crit) + pnorm(-d - Z_crit)
  return(power)
}

# 假设对照组等位基因频率p0=0.1，计算两种OR的效力
power_logistic(N_case=426, N_control=426*10, OR=0.258, p_control=0.1)
power_logistic(N_case=426, N_control=426*10, OR=2.306, p_control=0.1)
