#Ejecutar los scrips proporcionados anterriormente

# Abrir el proyecto desde su carpeta raíz, donde están datos/ y scripts/.
stopifnot(file.exists("datos/rehabilitacion.csv"))
d <- read.csv("datos/rehabilitacion.csv", stringsAsFactors=FALSE)
d$grupo <- factor(d$grupo, levels=c("Convencional","Neuromotor","Combinado"))
d$intensidad <- factor(d$intensidad, levels=c("Moderada","Alta"))
d$limitacion <- ordered(d$limitacion, levels=c("Alta","Moderada","Baja"))
stopifnot(nrow(d)==180, !anyDuplicated(d$id), all(d$meses>0))
dir.create("resultados",showWarnings=FALSE)
res <- list()
guardar <- function(clave, valor) res[[clave]] <<- unname(valor)
# Intervalos de Wald para GLM, explícitos para evitar confundirlos con perfiles.
ic_wald <- function(modelo) {
  b <- coef(modelo); se <- sqrt(diag(vcov(modelo)))
  cbind(estimacion=b, inferior=b-qnorm(.975)*se,
        superior=b+qnorm(.975)*se)
}

set.seed(20261207)
dir.create("datos", showWarnings = FALSE)
d <- expand.grid(replica=1:30,
                 intensidad=c("Moderada", "Alta"),
                 grupo=c("Convencional", "Neuromotor", "Combinado"))
n <- nrow(d)
d$id <- sprintf("SIM%03d", seq_len(n))
d$edad <- round(runif(n, 40, 78))
d$sesiones <- sample(6:18, n, replace=TRUE)
d$dolor0 <- sample(3:9, n, replace=TRUE)
d$distancia0 <- round(350 - 1.7*(d$edad-55) - 7*d$dolor0 + rnorm(n,0,30),1)
ef <- c(Convencional=0, Neuromotor=10, Combinado=20)[as.character(d$grupo)]
d$cambio <- round(8 + ef + 5*(d$intensidad=="Alta") +
                    13*(d$grupo=="Combinado" & d$intensidad=="Alta") +
                    1.4*d$sesiones + rnorm(n,0,12),1)
d$distancia6 <- d$distancia0 + d$cambio
z <- rnorm(n)
d$fuerza <- round(29 + 6*z + rnorm(n,0,3),2)
d$velocidad <- round(1.05 + .16*z + rnorm(n,0,.09),3)
d$levantarse <- round(14 - 2.3*z + rnorm(n,0,2.1),2)
d$equilibrio <- round(24 + 4*z + rnorm(n,0,4),2)
d$recuperacion <- rbinom(n,1,plogis(.8 + .95*(d$grupo=="Combinado") +
                                      .3*(d$grupo=="Neuromotor") -
                                      .025*(d$edad-55) - .16*d$dolor0))
latente <- .7*(d$grupo=="Combinado") + .25*(d$grupo=="Neuromotor") -
  .03*(d$edad-55) + rlogis(n)
d$limitacion <- as.character(cut(latente, c(-Inf,-.6,.9,Inf),
                                 labels=c("Alta","Moderada","Baja")))
d$meses <- round(runif(n,1,6),2)
d$caidas <- rpois(n,d$meses*exp(-.3 - .45*(d$grupo=="Combinado") +
                                  .018*(d$edad-60)))
t_evento <- rexp(n, rate=.015*exp(.65*(d$grupo=="Combinado") +
                                    .2*(d$grupo=="Neuromotor") -
                                    .018*(d$edad-55)))
t_censura <- runif(n,35,95)
d$dias <- round(pmin(t_evento,t_censura),2)
d$evento <- as.integer(t_evento<=t_censura)
d$replica <- NULL
write.csv(d,"datos/rehabilitacion.csv",row.names=FALSE)
mi <- d[,c("id","distancia6","grupo","edad","dolor0","distancia0","sesiones")]
# Mecanismo MAR simulado: depende solo de dolor0, que está observado.
prob_na <- plogis(-3.8 + .35*mi$dolor0)
mi$distancia6[runif(n)<prob_na] <- NA_real_
write.csv(mi,"datos/imputacion.csv",row.names=FALSE,na="")
rangos <- data.frame(
  dolor=c(1,2,2,3,4,4,5,6,6,7,8,9),
  adherencia=c(5,5,4,5,4,3,4,3,2,3,2,1),
  evaluador_a=c(1,1,2,2,2,3,3,3,4,4,4,4),
  evaluador_b=c(1,2,1,2,3,2,3,4,3,4,4,4))
write.csv(rangos,"datos/rangos.csv",row.names=FALSE)
mini <- data.frame(dias=c(2,4,5,7,8,10),evento=c(1,0,1,1,0,1))
write.csv(mini,"datos/km_manual.csv",row.names=FALSE)


# Preguntas 1 a 8. Ejecutar después de 00_cargar.R.
m1 <- lm(distancia6 ~ sesiones, data=d)
print(summary(m1)); print(confint(m1))
guardar("P1_intercepto",coef(m1)[1]); guardar("P1_beta",coef(m1)[2])
guardar("P1_ic_inf",confint(m1)[2,1]); guardar("P1_ic_sup",confint(m1)[2,2])
guardar("P1_p",coef(summary(m1))[2,4]); guardar("P1_r2",summary(m1)$r.squared)
guardar("P1_pred12",predict(m1,newdata=data.frame(sesiones=12)))
pc <- cor.test(d$fuerza,d$velocidad,method="pearson")
print(pc)
guardar("P2_r",pc$estimate);guardar("P2_p",pc$p.value)
guardar("P2_ic_inf",pc$conf.int[1]);guardar("P2_ic_sup",pc$conf.int[2])
tp <- t.test(d$distancia6,d$distancia0,paired=TRUE)
print(tp)
guardar("P3_media",tp$estimate);guardar("P3_t",tp$statistic)
guardar("P3_gl",tp$parameter);guardar("P3_p",tp$p.value)
guardar("P3_ic_inf",tp$conf.int[1]);guardar("P3_ic_sup",tp$conf.int[2])
tw <- t.test(cambio ~ intensidad,data=d,var.equal=FALSE)
print(tw)
guardar("P4_moderada",tw$estimate[1]);guardar("P4_alta",tw$estimate[2])
guardar("P4_t",tw$statistic);guardar("P4_gl",tw$parameter)
guardar("P4_p",tw$p.value);guardar("P4_ic_inf",tw$conf.int[1])
guardar("P4_ic_sup",tw$conf.int[2])
a1 <- aov(cambio ~ grupo,data=d)
print(summary(a1)); print(TukeyHSD(a1))
an1 <- summary(a1)[[1]]
guardar("P5_F",an1[1,"F value"]);guardar("P5_p",an1[1,"Pr(>F)"])
guardar("P5_gl1",an1[1,"Df"]);guardar("P5_gl2",an1[2,"Df"])
write.csv(TukeyHSD(a1)$grupo,"resultados/tukey.csv")
a2 <- aov(cambio ~ grupo * intensidad,data=d)
print(summary(a2));print(with(d,tapply(cambio,list(grupo,intensidad),mean)))
an2 <- summary(a2)[[1]]
guardar("P6_F_interaccion",an2[3,"F value"])
guardar("P6_p_interaccion",an2[3,"Pr(>F)"])
write.csv(with(d,tapply(cambio,list(grupo,intensidad),mean)),
          "resultados/medias_factoriales.csv")
mu <- lm(distancia6 ~ sesiones,data=d)
ma <- lm(distancia6 ~ sesiones + edad + distancia0,data=d)
mv <- lm(cbind(distancia6,fuerza) ~ sesiones + edad,data=d)
print(summary(ma))
guardar("P7_crudo",coef(mu)["sesiones"])
guardar("P7_ajustado",coef(ma)["sesiones"])
guardar("P7_ajust_ic_inf",confint(ma)["sesiones",1])
guardar("P7_ajust_ic_sup",confint(ma)["sesiones",2])
# Diagnósticos: independencia se justifica con el diseño, no con un test de residuos.
pdf("resultados/diagnosticos_lineales.pdf",width=8,height=8)
par(mfrow=c(2,2));plot(ma);dev.off()

# Preguntas 9 a 15.
mb <- glm(recuperacion ~ grupo + edad + dolor0,
          family=binomial(link="logit"),data=d)
print(summary(mb));print(exp(ic_wald(mb)))
wb <- ic_wald(mb)["grupoCombinado",]
guardar("P9_beta",wb[1]);guardar("P9_or",exp(wb[1]))
guardar("P9_inf",exp(wb[2]));guardar("P9_sup",exp(wb[3]))
guardar("P9_p",coef(summary(mb))["grupoCombinado",4])
nd <- data.frame(grupo=factor("Combinado",levels=levels(d$grupo)),
                 edad=60,dolor0=6)
guardar("P9_prob",predict(mb,nd,type="response"))
mo <- MASS::polr(limitacion ~ grupo + edad,data=d,
                 method="logistic",Hess=TRUE)
print(summary(mo));print(exp(coef(mo)))
guardar("P10_beta",coef(mo)["grupoCombinado"])
guardar("P10_or",exp(coef(mo)["grupoCombinado"]))
mp <- glm(caidas ~ grupo + edad + offset(log(meses)),
          family=poisson(link="log"),data=d)
print(summary(mp));print(exp(ic_wald(mp)))
wp <- ic_wald(mp)["grupoCombinado",]
guardar("P11_beta",wp[1]);guardar("P11_irr",exp(wp[1]))
guardar("P11_inf",exp(wp[2]));guardar("P11_sup",exp(wp[3]))
disp <- sum(residuals(mp,type="pearson")^2)/df.residual(mp)
guardar("P13_dispersion",disp)
# El caso 12 usa esta tabla independiente y ficticia de 120 pacientes.
tab <- matrix(c(36,24,24,36),nrow=2,byrow=TRUE,
              dimnames=list(programa=c("Supervisado","Domiciliario"),
                            recuperacion=c("Si","No")))
cc <- chisq.test(tab,correct=FALSE)
print(cc);print(cc$expected)
guardar("P12_chi",cc$statistic);guardar("P12_p",cc$p.value)
guardar("P12_min_esperado",min(cc$expected))
rr <- read.csv("datos/rangos.csv")
sp <- cor.test(rr$dolor,rr$adherencia,method="spearman",exact=FALSE)
ke <- cor.test(rr$evaluador_a,rr$evaluador_b,method="kendall",exact=FALSE)
print(sp);print(ke)
guardar("P14_rho",sp$estimate);guardar("P14_p",sp$p.value)
guardar("P15_tau",ke$estimate);guardar("P15_p",ke$p.value)
# Si hay empates, cor(..., method="kendall") calcula tau-b.
# Una asociación de rangos no prueba concordancia exacta entre evaluadores.

# Preguntas 16 a 18: evento=1 indica ALTA FUNCIONAL; 0 indica censura.
mini <- read.csv("datos/km_manual.csv")
km0 <- survival::survfit(survival::Surv(dias,evento) ~ 1,data=mini)
print(summary(km0));guardar("P16_S5",summary(km0,times=5)$surv)
guardar("P16_mediana",unname(summary(km0)$table["median"]))
km <- survival::survfit(survival::Surv(dias,evento) ~ grupo,data=d)
lr <- survival::survdiff(survival::Surv(dias,evento) ~ grupo,data=d,rho=0)
print(km);print(lr)
guardar("P17_chi",lr$chisq)
guardar("P17_gl",length(lr$n)-1)
guardar("P17_p",pchisq(lr$chisq,df=length(lr$n)-1,lower.tail=FALSE))
sk <- summary(km)
write.csv(data.frame(grupo=as.character(sk$strata),tiempo=sk$time,
                     supervivencia=sk$surv,n_riesgo=sk$n.risk),
          "resultados/curvas_km.csv",row.names=FALSE)
pdf("resultados/kaplan_meier.pdf",width=8,height=5)
plot(km,col=c("#1E3E52","#9D5028","#2C7660"),lty=1:3,lwd=2,
     xlab="Días desde el ingreso",ylab="Probabilidad de seguir sin alta funcional",
     mark.time=TRUE,conf.int=FALSE)
legend("topright",legend=levels(d$grupo),col=c("#1E3E52","#9D5028","#2C7660"),
       lty=1:3,lwd=2,bty="n");dev.off()
mc <- survival::coxph(survival::Surv(dias,evento) ~ grupo + edad + dolor0,
                      data=d,x=TRUE)
print(summary(mc));print(survival::cox.zph(mc))
sc <- summary(mc)
guardar("P18_hr",sc$conf.int["grupoCombinado","exp(coef)"])
guardar("P18_inf",sc$conf.int["grupoCombinado","lower .95"])
guardar("P18_sup",sc$conf.int["grupoCombinado","upper .95"])
guardar("P18_p",sc$coefficients["grupoCombinado","Pr(>|z|)"])


# Preguntas 19 a 21. Solo medidas basales para PCA/clustering exploratorio.
X <- d[,c("fuerza","velocidad","levantarse","equilibrio")]
pca <- prcomp(X,center=TRUE,scale.=TRUE)
pr <- pca$sdev^2/sum(pca$sdev^2)
print(pr);print(cumsum(pr));print(pca$rotation)
for(i in 1:4) guardar(paste0("P20_prop",i),pr[i])
write.csv(pca$rotation,"resultados/cargas_pca.csv")
set.seed(2026)
Z <- scale(X)
km3 <- kmeans(Z,centers=3,nstart=50)
print(km3$centers);print(km3$size)
write.csv(km3$centers,"resultados/centroides.csv")
sil <- sapply(2:6,function(k) {
  set.seed(2026)
  g <- kmeans(Z,centers=k,nstart=50)
  mean(cluster::silhouette(g$cluster,dist(Z))[,"sil_width"])
})
print(data.frame(k=2:6,silueta=sil))
# Flujo predictivo libre de la fuga mostrada en la pregunta 19:
set.seed(2026)
ids_train <- sample(d$id,size=floor(.7*nrow(d)))
train <- d[d$id %in% ids_train,]
test <- d[!d$id %in% ids_train,]
predictores <- c("edad","fuerza","velocidad")
Xtrain <- scale(train[,predictores])
Xtest <- scale(test[,predictores],center=attr(Xtrain,"scaled:center"),
               scale=attr(Xtrain,"scaled:scale"))
train_modelo <- data.frame(recuperacion=train$recuperacion,Xtrain)
test_modelo <- data.frame(Xtest)
clasificador <- glm(recuperacion ~ .,data=train_modelo,family=binomial())
prob <- predict(clasificador,newdata=test_modelo,type="response")
print(table(observado=test$recuperacion,predicho=as.integer(prob>=.5)))
# Es una demostración de partición. Ajustar hiperparámetros y preprocesamiento
# dentro de cada fold de validación, sin consultar el conjunto de prueba.

# Preguntas 22 y 23. Imputación para INFERENCIA, no preprocesamiento predictivo.
if (!requireNamespace("mice",quietly=TRUE))
  stop("Instale mice antes de ejecutar: install.packages('mice')")
mi <- read.csv("datos/imputacion.csv",stringsAsFactors=FALSE)
mi$grupo <- factor(mi$grupo,levels=levels(d$grupo))
ids_mi <- mi$id
mi$id <- NULL                         # El identificador nunca se imputa.
ini <- mice::mice(mi,maxit=0,printFlag=FALSE)
met <- ini$method; met[] <- ""; met["distancia6"] <- "pmm"
pred <- ini$predictorMatrix
pred[,] <- 0
pred["distancia6",c("grupo","edad","dolor0","distancia0","sesiones")] <- 1
imp <- mice::mice(mi,m=20,maxit=20,method=met,predictorMatrix=pred,
                  seed=2026,printFlag=FALSE)
ajustes <- with(imp,lm(distancia6 ~ grupo + edad + dolor0 + distancia0 + sesiones))
combinado <- mice::pool(ajustes)
print(summary(combinado,conf.int=TRUE))
print(imp$loggedEvents)
write.csv(summary(combinado,conf.int=TRUE),"resultados/imputacion_pool.csv",
          row.names=FALSE)
pdf("resultados/diagnostico_imputacion.pdf",width=8,height=5)
print(plot(imp));dev.off()
guardar("P22_perdidos",sum(is.na(mi$distancia6)))
guardar("P22_pct",100*mean(is.na(mi$distancia6)))
# Ejercicio manual de reglas de Rubin: 3 estimaciones independientes dadas.
Q <- c(2,2.4,2.2); U <- rep(.16,3); m <- length(Q)
Qbar <- mean(Q); Ubar <- mean(U); B <- var(Q)
Tvar <- Ubar + (1+1/m)*B
guardar("P23_Qbar",Qbar);guardar("P23_Ubar",Ubar)
guardar("P23_B",B);guardar("P23_T",Tvar);guardar("P23_SE",sqrt(Tvar))
# No promediar p-valores ni analizar únicamente complete(imp,1).
# En datos reales: revisar convergencia, plausibilidad, Monte Carlo y MNAR.


