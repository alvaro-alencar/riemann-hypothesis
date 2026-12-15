# Etapa 157 — Auditoria da discrepância bilateral e ampliação do nível admissível

15/12/2026. HEAD inicial 331c254a695a3fb59f3f13be23d1b21cca08bee1 (156), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas as etapas 149, 150, 154, 155 e 156. Não reivindicamos novidade científica. A etapa resolve diretamente a hipótese de contagem por banda explicitada em 156 §4, com uma estimativa mais forte; não valida automaticamente todas as outras passagens da pesquisa.

## 1. Lema incondicional

Sejam n>=2, H=2n+1, n²<=s<=t<=(n+1)², h=t-s, d,l1,l2 inteiros positivos, n/d<=R<=B<=n+1. Conte pares de inteiros positivos U,V com R<U<=B, l1|U, l2|V, s<dUV<=t. Para a,b>=0 fixos com d<=n^a, l_i<=n^(2b), a+2b<1 e a/2+b<=1/6, vale uniformemente

    C = h log(B/R)/(d l1 l2) + O(n^(2/3) log(2n)).

A constante pode ser tomada absoluta nessas faixas. Não se exige coprimalidade, primalidade nem paridade de U,V. Em particular, a=b=1/16 é admissível, assim como a=.02 e b=.01 de 156.

## 2. Prova da contagem, com sinais e extremos

A igualdade exata é

    C = sum_{R<l1*j<=B} [floor(t/(d l1 l2 j))-floor(s/(d l1 l2 j))].

Usar floor(x)=x-{x}. Assim o termo de partes fracionárias tem sinal negativo para t e positivo para s; não é preciso que os dois conjuntos de partes fracionárias sejam independentes. A convenção (s,t] e (R,B] é exata inclusive quando algum extremo é inteiro. Para intervalos com inclusão diferente pode-se tomar limites laterais, pois a estimativa é uniforme em extremos reais; na janela aberta os extremos também têm W=0.

A parcela linear é h/(d l1 l2) sum_{R/l1<j<=B/l1}1/j. Por comparação integral, a soma harmônica difere de log(B/R) em O(l1/R), uniformemente inclusive se o intervalo não contém inteiros. Logo o erro na contagem é O(h/(d l2 R))=O(1), dado dR>=n.

Particione a banda U em O(log(2n)) intervalos dentro de [P,2P], com P>=n/d e P<=n+1 (por exemplo a partir de R). Para T=s ou t, k>=1, considere f(j)=kT/(d l1 l2 j), e(x)=exp(2pi i x). Em j~P/l1 a segunda derivada é positiva:

    f''(j)=2kT/(d l1 l2 j³) ~ kT l1²/(d l2 P³).

A razão entre as curvaturas extremas é <=8. O comprimento do bloco em j é O(P/l1). Como a+2b<1, P/l1>=n^(1-a-2b)>=1. Van der Corput, segundo teste (Graham–Kolesnik, teorema 2.2), fornece

    |S_k| << sqrt(kT/(d l2 P)) + P^(3/2) sqrt(d l2)/(l1 sqrt(kT))
           << sqrt(kn) + n^(1/2+a/2+b)/sqrt(k).

A primeira parcela usa dP>=n; a segunda usa T>=n², P<=n+1. Para curvatura grande usa-se o limite trivial, já dominado pela primeira parcela da estimativa de van der Corput (com eventual termo de borda absorvido). A fórmula vale para blocos truncados, sem alargar a banda aritmética.

A desigualdade padrão de Erdős–Turán para a discrepância NÃO normalizada D* dos M pontos {T/(d l1 l2 j)} é

    D* << M/(K+1) + sum_{1<=k<=K}|S_k|/k.

Aqui não há fator K adicional multiplicando a soma (conferir Proinov, 1988, teorema A, eq.1). Pela identidade integral x=integral_0^1 1_{x>=u}du para 0<=x<1, segue |sum {T/(d l1 l2 j)}-M/2|<=D*. Escolha K=floor(n^(1/3)). Com M=O(n), sum k^(-1/2)<<sqrt K e sum k^(-3/2)<<1,

    D* << n^(2/3)+n^(1/2) sqrt K+n^(1/2+a/2+b) << n^(2/3).

Somar os dois extremos e os blocos prova o lema. Não há necessidade de estimar a diferença de fases por uma expansão em h, nem de excluir divisibilidades exatas. Nenhuma hipótese sobre zeros da zeta.

## 3. Efeito na transferência de 154–156

Conserve as definições de J, d, m, W e agrupamento de 154/156. O lema remove a hipótese específica de discrepância por componente de 156 §4. Não implica, sozinho, a validade do agrupamento, do momento inclinado ou da extensão das cotas a outras classes.

Para o custo das bandas, os pares (d,c), com c|d, são no máximo

    sum_{d<=n^a} tau(d) <= n^a(1+a log n),

por contar pares de fatores de produto <=n^a. Não é preciso usar n^(2a) como antes. Cada expansão dos dois quadrados do crivo tem <=D^4 termos de módulo <=1, com l1,l2<=D² e D=floor(n^b). Mantendo a contagem de componentes e altura O(4^m log n) de 154, e a integração do peso W de altura limitada, a contribuição normalizada do erro de discrepância é

    O(4^m (log(2n))³ n^(a+4b-1/3)).

Isto melhora o erro anterior de 156, O(4^m n^(-9/200) L²), para O(4^m L³ n^(-41/150)) nos mesmos parâmetros a=1/50,b=1/100. Além disso, podemos escolher a=b=1/16, com expoente -1/48, mantendo a=o(1) NÃO necessário: a é uma constante positiva. Para m=O(loglog n), o erro é menor que qualquer potência negativa de log n em ambos os casos. Esta é uma ampliação concreta do orçamento do crivo, não uma melhoria automática de sua constante principal. O erro geométrico de fronteira de 154 permanece separado; sua prova e o controle da cauda não foram refeitos integralmente aqui. A escolha mais ampla de D não torna lícito crivar por primos acima do corte de rugosidade Y, nem estender Y até n^b sem refazer o argumento de Rankin.

## 4. Evidências executadas e fontes

bilateral_discrepancy_audit_test.js, commit f0835064c9f4297dbdc61b102e99cfafc0ab61b8, blob 53a4bb41fdc3e6c8a188a5e00b8834ac3e6f25c5. O corpo run foi executado duas vezes em V8, saídas idênticas:

    {"cases":2400,"terms":13663,"ties":20,"empty":2166,"harmonicChecks":2400,"maxRatio":0.046854829210770395}

Os 2400 casos determinísticos (com possíveis repetições) usam n entre 20 e 250 e d,l1,l2 até 12, incluindo valores fora dos limites assintóticos de §1: são testes da identidade exata, não ensaios da uniformidade em potências. O resultado por pisos (BigInt) foi comparado a enumeração direta por t e U, com 13663 identidades de restos e 20 termos com ao menos um extremo divisível. 2166 contagens são zero. As verificações harmônicas e a razão de erro são em ponto flutuante; o máximo observado NÃO é constante universal. O código publicado foi recuperado e comparado integralmente. Não foi executado build remoto.

Fontes: S.W. Graham e G. Kolesnik, Van der Corput's Method of Exponential Sums (1991), teorema 2.2, p.8, imagem conferida em https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . P.D. Proinov, On the Erdős–Turán Inequality on Uniform Distribution I (1988), teorema A, eq.(1), texto consultado em https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-64/issue-1/On-the-Erd%C3%B6s-Tur%C3%A1n-inequality-on-uniform-distribution-I/10.3792/pjaa.64.27.pdf ; também Montgomery–Vaughan, Multiplicative Number Theory II, teorema F.3, p.396, https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf . A inspeção visual destas duas últimas fontes falhou; não alegamos tê-las conferido por imagem. Os passos da aplicação ao produto hiperbólico e a contabilidade foram derivados acima.

## 5. Decisão e limites

Priorizar a auditoria do elo de discrepância, explicitamente deixado como hipótese nas últimas etapas, em vez de introduzir nova repartição de q. A contagem bilateral agora tem demonstração autônoma a partir de dois teoremas clássicos; não houve revisão por terceiro, certificação Lean ou auditoria integral das etapas 154–156. Não houve ganho novo no termo principal, em R_Q ou em E_Q global; Legendre e RH permanecem em aberto. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa.
