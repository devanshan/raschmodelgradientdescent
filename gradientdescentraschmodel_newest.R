#100 students 5 difficulties
U<-100
Q<-5
ind_u<-rep(1,U)
ind_q<-rep(1,Q)
I_U<-diag(U)
I_Q<-diag(Q)

D<-cbind(kronecker(ind_q,I_U),kronecker(I_Q,ind_u))
D[1,]
abilities<-rep(5,U)
difficulties<-1:Q
x<-c(abilities,-1*difficulties)
Sigma=diag(length(x))
D%*%x
y<-sign(D%*%x+rnorm(Q*U))
y
lossfunction<-function(x,Sigma,D,y){
  my.vec<-rep(0,length(y))
  for(m in 1:length(y)){
    my.vec[m]<-log(pnorm(y[m]*D[m,]%*%x))
  }
  return(-1*sum(my.vec)+.5*t(x)%*%solve(Sigma)%*%x)
}



#take the derivative with respect to x_{i}
dlossfunction<-function(x,Sigma,D,y,i){
  my.vec<-rep(0,length(y))
  #derivative of first component
  for(m in 1:length(y)){
    my.vec[m]<-(1/(pnorm(y[m]*D[m,]%*%x)))*(y[m]*D[m,i]*dnorm(y[m]*D[m,]%*%x))
  }

  #derivative of the quadratic form
  dquadform<-sum(x*Sigma[i,])+sum(x*Sigma[,i])
  return(-1*sum(my.vec)+.5*dquadform)
}


#take the derivative with respect to x_{i}
dlossfunction<-function(x,Sigma,D,y,i){
  my.vec<-rep(0,length(y))
  #derivative of first component
  for(m in 1:length(y)){
    my.vec[m]<-(1/(pnorm(y[m]*D[m,]%*%x)))*(y[m]*D[m,i]*dnorm(y[m]*D[m,]%*%x))
  }

  #derivative of the quadratic form
  dquadform<-sum(x*Sigma[i,])+sum(x*Sigma[,i])
  return(-1*sum(my.vec)+.5*dquadform)
}


niter<-200
grad_components<-rep(0,length(x))
x.hist<-matrix(0,nrow=length(x),ncol=niter)
#initialize
function_evaluations<-rep(0,200)
x.hist[,1]<-c(rep(-4,100),(1:Q))
for(iter in 2:niter){
  #gradient
  x<-x.hist[,iter-1]
  for(s in 1:length(x)){
    grad_components[s]<-dlossfunction(x,Sigma,D,y,s)
  }
  #compute update
  x.hist[,iter]<-x.hist[,iter-1]-.02*grad_components
  #for( i in 1:10){x.hist[100+i,iter]<-max(x.hist[100+i,iter],0)}
  function_evaluations[iter]<-lossfunction(-1*x.hist[,iter],Sigma,D,y)
  # if(function_evaluations[iter]>function_evaluations[iter-1]){
  #   #x.hist[,iter]<-x.hist[,iter-1]
  #   function_evaluations[iter]<-function_evaluations[iter-1]
  # }

}
function_evaluations
plot(function_evaluations)
y.pred<-sign(D%*%(x.hist[,200]))
y.pred
x.hist[,200]
#misclassification rate
length(which((y.pred-y)!=0))/1000








#take the derivative with respect to x_{i} subject to the last 10 elements positive
#we represent delta=log(b)and maximize with respect to delta
# dlossfunctionpos<-function(x,Sigma,D,y,i){
#   my.vec<-rep(0,length(y))
#   #derivative of first component
#   if(i>100){
#     for(m in 1:length(y)){
#       my.vec[m]<-(1/(pnorm(y[m]*D[m,]%*%x)))*(y[m]*D[m,i]*(-1*x[i])*dnorm(y[m]*D[m,]%*%x))
#     }
#     dquadform<- (-1*x[i])*(sum(x*Sigma[i,])+sum(x*Sigma[,i]))
#   }else{
#     for(m in 1:length(y)){
#       my.vec[m]<-(1/(pnorm(y[m]*D[m,]%*%x)))*(y[m]*D[m,i]*dnorm(y[m]*D[m,]%*%x))
#     }
#     dquadform<-sum(x*Sigma[i,])+sum(x*Sigma[,i])
#   }
#
#
#
#   #derivative of the quadratic form
#
#   return(-1*sum(my.vec)+.5*dquadform)
# }


#use subgradient descent to minimize loss with respect to -x

dlossfunctionpos<-function(x,Sigma,D,y,i){
  my.vec<-rep(0,length(y))
  vec.components3<-rep(0,length(y))
  #derivative of first component
  if(i>100){
    for(m in 1:length(y)){
      vec.components3[m]<-pnorm(y[m]*D[m,]%*%x)
      vec.components3[which(vec.components3==1)]<-.999999
      my.vec[m]<- (1/(1-vec.components3[m]))*(y[m]*D[m,i]*dnorm(y[m]*D[m,]%*%x))
    }
    dquadform<- (sum(x*Sigma[i,])+sum(x*Sigma[,i]))
    if(x[i]==0){
      return(.5*(sum(my.vec)+.5*dquadform))
    }else{
      return(sum(my.vec)+.5*dquadform)
    }

  }else{
    for(m in 1:length(y)){
      vec.components3[m]<-pnorm(y[m]*D[m,]%*%x)
      vec.components3[which(vec.components3==1)]<-.999999
      my.vec[m]<-(1/(1-vec.components3[m]))*(y[m]*D[m,i]*dnorm(y[m]*D[m,]%*%x))
    }
    dquadform<-sum(x*Sigma[i,])+sum(x*Sigma[,i])
    return(sum(my.vec)+.5*dquadform)
  }



  #derivative of the quadratic form


}







x.init<-c(rep(-4,U),(1:Q))
estimate_subgrad_descent<-function(x.init,niter=200,Q=4){
  grad_components<-rep(0,length(x))
  x.hist<-matrix(0,nrow=length(x),ncol=niter)
  #initialize
  function_evaluations<-rep(0,niter)
  x.hist[,1]<-x.init
  for(iter in 2:niter){
    #gradient
    x<-x.hist[,iter-1]
    print(x)
    for(s in 1:length(x)){
      grad_components[s]<-dlossfunctionpos(x,Sigma,D,y,s)
    }
    #compute update
    x.hist[,iter]<-x.hist[,iter-1]-.02*grad_components
    for( i in 1:Q){x.hist[U+i,iter]<-max(x.hist[U+i,iter],0)}
    function_evaluations[iter]<-lossfunction(-1*x.hist[,iter],Sigma,D,y)
    # if(function_evaluations[iter]>function_evaluations[iter-1]){
    #   #x.hist[,iter]<-x.hist[,iter-1]
    #   function_evaluations[iter]<-function_evaluations[iter-1]
    # }
    
  }
  return(list(x.hist=x.hist,function_evaluations=function_evaluations,grad_components=grad_components))
}

res<-estimate_subgrad_descent(x.init)

x.hist<-res$x.hist




function_evaluations<-res$function_evaluations
plot(res$function_evaluations)
grad_components<-res$grad_components

grad_components



# niter<-200
# x.init<-c(rep(-4,U),(1:Q))
# x<-x.init
# grad_components<-rep(0,length(x))
# x.hist<-matrix(0,nrow=length(x),ncol=niter)
# #initialize
# function_evaluations<-rep(0,niter)
# x.hist[,1]<-x.init
# for(iter in 2:niter){
#   #gradient
#   x<-x.hist[,iter-1]
#   print(iter)
#   print(x)
#   for(s in 1:length(x)){
#     grad_components[s]<-dlossfunctionpos(x,Sigma,D,y,s)
#   }
#   #compute update
#   x.hist[,iter]<-x.hist[,iter-1]-.02*grad_components
#   for( i in 1:Q){x.hist[U+i,iter]<-max(x.hist[U+i,iter],0)}
#   function_evaluations[iter]<-lossfunction(-1*x.hist[,iter],Sigma,D,y)
#   # if(function_evaluations[iter]>function_evaluations[iter-1]){
#   #   #x.hist[,iter]<-x.hist[,iter-1]
#   #   function_evaluations[iter]<-function_evaluations[iter-1]
#   # }
#   
# }
# grad_components
# 
# print(iter)
# x<-x.hist[,37]
# #x.hist[,38]
# for(s )
# my.vec<-rep(0,length(y))
# vec.components1<-rep(0,length(y))
# vec.components2<-rep(0,length(y))
# vec.components3<-rep(0,length(y))
# for(m in 1:length(y)){
#     vec.components1[m]<-y[m]*D[m,]%*%x
#     vec.components2[m]<-dnorm(y[m]*D[m,]%*%x)
#     vec.components3[m]<-pnorm(y[m]*D[m,]%*%x)
#     vec.components3[which(vec.components3==1)]<-.9999
#     my.vec[m]<- (1/(1-vec.components3[m]))*(y[m]*D[m,1]*dnorm(y[m]*D[m,]%*%x))
#   }
# dquadform<- (sum(x*Sigma[i,])+sum(x*Sigma[,i]))
# my.vec
# vec.components1
# vec.components2
# vec.components3
# 1/(1-vec.components3)














plot(function_evaluations)
#-1*x.hist[,200]
# dlossfunction(x.hist[,1],Sigma,D,y,1)
# x.hist[,30]-x.hist[,29]
# x.hist[,1000]-x.hist[,999]
# x.hist[,1079]
y.pred<-sign(D%*%(-1*x.hist[,200]))
y.pred
#misclassification rate
length(which((y.pred-y)!=0))/1000
#which((y.pred-y)!=0)
#5.8% missclassification rate
#x.hist[101:110,100]
#now sample questions using the predicted difficulties by matching the quantiles
#i.e a student with a skill level in the 80th percentile will receive a question with difficulty in 80th percentile:
#replace with U

#quantiles


sample_difficulties<-function(x.hist,a.subject,U,Q){
  a<- -1*x.hist[1:U,200]
  a<-c(a,a.subject)
  #replace with +Q
  b<- x.hist[(U+1):(U+Q),200]
  percentiles_a<-rank(a)/length(a)
  #reestimate parameters after each iteration and resample using quantiles or 
  #estimate the probabilities of student getting each of the problems correct
  #rescale them using importance weighting 
  #then sample using multinomial
  #get the probabilities of each student getting each question correct
  probs<-pnorm(kronecker(a,rep(1,length(b)))-rep(b,times=length(a)))
  probs.mat<-matrix(0,ncol=length(b),nrow=length(a))
  for(i in 1:length(a)){
    # print(i*length(b))
    # print()
    #print(length(probs[((i-1)*length(b)+1):(i*length(b))]))
    probs.mat[i,]<-probs[((i-1)*length(b)+1):(i*length(b))]
  }
  probs.mat
  normalize<-function(x){x/sum(x)}
  apply(probs.mat,2,normalize)
  for(i in 1:length(a)){
    probs.mat[i,]<-probs.mat[i,]/sum(probs.mat[i,])
  }
  #sample from the multinomial
  difficulties<-rep(0,length(a))
  for(i in 1:length(a)){
    difficulties[i]<-sample(1:length(b),prob=probs.mat[i,])
  }
  
  return(difficulties)
}


#sampled difficulties 
#difficulties
# within a difficulty sample the question 
#questions.sim<-rep(1:5,length(a))
#partitioned vector
bin_vector_by_quantiles<-function(questions.sim,bins.num){
  questions.sim.quants<-quantile(questions.sim,((1:bins.num)/bins.num))
  bins.list<-list()
  bins.list2<-list()
  indic.mat.prev<-rep(0,length(questions.sim))
  for(i in 1:length(questions.sim.quants)){
    if(i>1){
      indic.mat.prev<-ifelse(questions.sim<questions.sim.quants[i-1],1,0)
    }
    indic.mat<-ifelse(questions.sim<questions.sim.quants[i]|questions.sim==questions.sim.quants[i],1,0)
    inds<-which((1-indic.mat.prev)*indic.mat!=0)
    bins.list[[i]]<-questions.sim[inds]
    bins.list2[[i]]<-inds
  }
  bins.list
  bins.list2
  return(list(bins.list=bins.list,bins.list2=bins.list2))
}

questions<-read.csv('openstax_biology_ch12_2_true_false_100.csv')
#ensure that all 5 difficulty levels are represented
inds_replace<-sample(1:length(questions$difficulty_1_to_5),5)
questions$difficulty_1_to_5[inds_replace]<-5


#samplequestion
questions$difficulty_1_to_5
sample_question<-function(question_diff,difficulties,num){
  bins.list2<-bin_vector_by_quantiles(questions$difficulty_1_to_5,num)$bins.list2
  #sample from the apppropriate bin
  question_index<-rep(0,length(difficulties))
  for(i in 1:length(difficulties)){
    question_index[i]<-sample(bins.list2[[difficulties[i]]],1)
  }
  return(question_index)
  
}




init_sampler <- function(){
  a.subject <- readline("What is your skill level")  
  n.questions <- readline("How many questions do you want to answer today ")
  a.subject <- as.numeric(unlist(strsplit(a.subject, ",")))
  n.questions <- as.numeric(unlist(strsplit(n.questions, ",")))
  return(list(a.subject=a.subject,n.questions=n.questions))
}
l<-init_sampler()
a.subject<-as.numeric(l[[1]])
n.questions<-as.numeric(l[[2]])
a.subject
difficulties<-sample_difficulties(-1*x.hist,a.subject,U,Q)
#get binned vector in of difficulties of questions on the new 

#sampled question 


#questions$correct_answer_true_false

for(i in 1:n.questions){
  sampled_questions<-sample_question(questions$difficulty_1_to_5,difficulties,5)
  print('Answer the following question by typing True or False')
  response<-readline(questions$statement[sampled_questions[length(sampled_questions)]])

  if(response==questions$correct_answer_true_false[sampled_questions[length(sampled_questions)]]){
    print('Correct')
  }else{
    print('Incorrect')
  }
}





# length(-1*x.hist[,200])
# -1*x.hist[U+1:,200]







# question_index
# #sample thenext  question for each students in our original 
# questions$statement[question_index]
# 
# difficulties
# 











#then sample from the bin based on the b_{j}












# v<-c(1,2,3)
# sum(v/sum(v))
# 






#write the skills as b= -exp(delta)

#complexity of algorithm




#coordinate descent step to minimize a and di





# Sigma<-diag(length(x))
# dlossfunction(x,Sigma,D,y,1)
# lossfunction(x,Sigma,D,y)
