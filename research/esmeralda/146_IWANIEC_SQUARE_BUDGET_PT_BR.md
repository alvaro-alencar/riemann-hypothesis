# Etapa 146 — Constante pontual melhorada para quadrados próprios por Iwaniec

14/12/2026 (Brasília). HEAD inicial 59f763fa6646f6e86d9b9d6c986e8ab13586d8a2, etapa 145; main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 82, 108, 119, 142, 144–145. Decisão: reexaminar R_Q, que não fora melhorado nas últimas rodadas, usando uma entrada externa independente dos crivos internos. Não se reivindica prioridade científica.

## 1. Resultado
H=2n+1, W(t)=w((t-n²)/H), w(v)=30v²(1-v)² no suporte; C_Q=sum_{(a,Q)=1}1/a²; R_Q=sum_{a>=2,(a,Q)=1} sum_{m>=1,(m,Q)=1} Lambda(m) W(a²m). Para todo Q (inclusive escolhido após a janela), temos uniformemente

    R_Q/H <= (36/11+o(1))(C_Q-1)+o(1/(log n loglog n)).

Para Q_*(n) o maior primorial <=n^delta, delta>0 fixo (na faixa de 82 quando combinada com as outras conclusões daquela etapa),

    limsup_{n->infty} delta log n loglog n R_{Q_*}(n)/H <= 36/11.

A constante pontual anterior de 82 era 4. A redução relativa do coeficiente superior é 2/11=18,18%; não é redução medida de R_Q nem melhora de sua ordem. Não usamos RH, lemas assinados 105–108 ou crivo interno 122.

## 2. Fonte e cuidado de uniformidade
H. Iwaniec, On the Brun-Titchmarsh theorem, J. Math. Soc. Japan 34 (1982), 95–123, teorema 14, p.121 e fórmula imediatamente posterior, DOI 10.2969/jmsj/03410095:
https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf#page=27
Para theta FIXO em (1/3,1), o par (1/2,1/2) dá eta(theta)=5theta/3-2/9 e
    pi(x+x^theta)-pi(x) <= (2+eps)x^theta/(eta(theta) log x), x>=x0(eps,theta).
O texto da p.121 foi recuperado pela busca indexada; abertura direta foi bloqueada por aviso de segurança, a cópia J-STAGE não abriu e screenshot falhou (não retornou PDF). Não afirmamos inspeção visual. Corroboração: Carneiro, Milinovich e Soundararajan, Fourier optimization and prime gaps, arXiv:1708.04122, seção 1.2, https://arxiv.org/abs/1708.04122 , que cita a constante 36/11 na escala sqrt(x). Não usamos hipótese de RH daquele trabalho. A escala de R_Q é MAIS CURTA que sqrt(x) por fatores polilogarítmicos; aplicar diretamente o caso theta=1/2 não seria válido. Tampouco substituímos theta por uma variável tendendo a 1/2 no teorema sem uniformidade.

## 3. Transferência por cobertura sem hipótese de uniformidade
Ponha L=log n, T=floor(L^4), M=floor(L). Para a<=T e 0<=j<M, tome
    x=n²/a²+j H/(M a²), h=H/(M a²).
Os x são n^(2+o(1)), h=n^(1+o(1)), uniformemente. Fixe 1/3<theta<1/2 e eps>0. Cubra (x,x+h] por k=ceil(h/x^theta) intervalos consecutivos de comprimento x^theta, iniciados em y_i=x+i x^theta, i=0,...,k-1. Cada um é contido em (y_i,y_i+y_i^theta], pois y_i>=x. O excesso total é <x^theta; x^theta/h=o(1) uniformemente porque theta<1/2 fixo, mesmo para a=T. Também y_i/x=1+o(1) uniformemente. Assim, por Iwaniec, multiplicando por log(x+h) para os primos do intervalo original,
    sum_{x<p<=x+h} log p <= [(2+eps)/eta(theta)+o(1)] k x^theta
                           <= [(2+eps)/eta(theta)+o(1)] h.
O limiar x0 é atingido uniformemente, pois x>=n²/T²->infinito. Multiplique pelo supremo de w no j-ésimo pedaço e some j; a soma de Darboux superior é 1+O(1/M). Portanto P_a/H<= [(2+eps)/eta(theta)+o(1)]/a² uniformemente em a<=T. A prova também vale para a=1. Tomar limsup da constante uniforme, então eps->0 e theta->1/2 por baixo, dá 36/11+o(1). O o(1) não é efetivo aqui, e a ordem de limites é essencial.

## 4. Caudas e conclusão
Para a>T até n^(2/3), conte pares (a,m) com a²m na janela por H/a²+1. Acima desse corte, m<=O(n^(2/3)) e o intervalo (n/sqrt(m),(n+1)/sqrt(m)) tem no máximo um inteiro a. Multiplique por sup w log((n+1)²), obtendo O((H/T+n^(2/3))L)=o(H/(L log L)). Para a<=T e m=p^e, e>=2, a faixa de bases tem comprimento <=1 (concavidade), há O(L) expoentes e cada peso é O(L), logo custo O(T L²), também desprezível. Todas as caudas são positivas; remover filtros só aumenta o majorante. Na faixa de primos, mantenha (a,Q)=1 e descarte (p,Q)=1, que só reduz a soma. Somando P_a/H obtém-se o enunciado uniforme, inclusive Q arbitrário. Pela otimização e TNP da etapa 82, C_{Q_*}-1~1/(delta L log L), o que dá a segunda afirmação. Nenhum limiar explícito para a nova constante. O piso relativo em média de 82 não é alterado.

## 5. Verificações executadas
Código square_budget_iwaniec_cover_test.js, corpo run executado duas vezes no V8, saídas idênticas:
{"partitions":75,"tiles":1350,"rootChecks":1350,"exactWeights":605,"foldChecks":146625}
Coberturas inteiras análogas à cobertura real (extremos racionais arredondados para baixo), potências e raízes via BigInt sem tolerância; duas escolhas racionais de theta; verificação de cobertura, excesso menor que um bloco e partição sem omissão. Também regressão independente da identidade R_Q por enumeração dos divisores quadrados e por fatoração da etapa 35, pesos positivos inteiros p em vez de log p e numerador inteiro do kernel. Estes testes não verificam o teorema 14, a assíntota de primos, nem o limiar x0.

## 6. Limites
Ganho: redução da constante superior de R_Q para TODAS as janelas e módulos, independente de RH. Não se altera a ordem do orçamento; não se obtém cota nova para E_Q/H<2, nem prova de Legendre/RH. Sem auditoria independente ou certificação Lean. O próximo gargalo continua a massa assinada livre de quadrados, não a otimização da constante de R_Q. Nenhum merge, force, PR upstream, build remoto solicitado ou despesa externa.
