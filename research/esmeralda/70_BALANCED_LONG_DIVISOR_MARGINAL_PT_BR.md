# Etapa 70 — Extensão pontual de incidências acima da raiz para fatores equilibrados

11/12/2026. HEAD inicial 7c709b30e96f7e2bc77a86615719d010cabb0c7d (69). Lidas 66–69 e as Etapas 34–35 no commit cab7e815b196141927deb0db14c96c5bd9d8a7af. A obstrução da Etapa 69 invalida a extensão irrestrita; aqui obtemos uma extensão restrita, ainda uniforme em pesos separáveis arbitrários e móveis. Nenhuma hipótese RH, nenhuma entrada de primos na própria janela, nenhuma dependência das assíntotas das Etapas 63–65. Prova textual, sem revisão independente nem alegação de originalidade.

## 1. Enunciado incondicional

Sejam X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Fixe eps=1/100000, eta=eps/4. Sejam alpha(p), gamma(q) pesos complexos de módulo <=1, que podem depender arbitrariamente de n. Para todo intervalo I contido em (n,n^(11/10)], todo Q<=n^eps, e todos esses pesos, defina

    M = sum_{(t,Q)=1} mu²(t) W(t)
          sum_{p,q primos distintos, p,q>n^(1/4), pq in I, pq|t}
               alpha(p) gamma(q).

Então, uniformemente em I,Q,alpha,gamma,

    M = H delta(Q)
           sum_{p,q distintos, p,q>n^(1/4), pq in I, (pq,Q)=1}
              alpha(p) gamma(q)/[(p+1)(q+1)]
          + O(n^(1-eta)),

    delta(Q) = zeta(2)^(-1) prod_{p|Q} p/(p+1).

Os pares são ordenados. A condição de produto implica p,q<=n^(17/20)<n, excluindo a faixa de fatores próximos de n usada na Etapa 69. O erro é o(H/log^M n) para qualquer M fixo (aqui M na notação de erro é um expoente, não a incidência). A faixa estritamente acima de n é nova em relação à Etapa 66. Não se afirma estimativa relativa para cada par individualmente, nem extensão a n^(4/3).

## 2. Expansão quadrática e modo zero

Inclua temporariamente repetições p=q: na população livre de quadrados a incidência é exatamente zero nesses casos. Restrinja (pq,Q)=1. Pela identidade mu²(t)=sum_{a²|t} mu(a), trunque a<=T=floor(n^eps). A cauda física é suportada em O(H/T+n^(2/3)) inteiros: conte múltiplos de a² até a<=n^(2/3); acima, o cofator t/a²=O(n^(2/3)) fixa um intervalo de a de comprimento <=1. Cada t possui O(1) fatores primos distintos >n^(1/4), pois t<(n+1)², e O(1) pares ordenados. O peso absoluto da cauda em a é <=tau(t)<<n^(eps/4), pela cota elementar de divisor. O erro total é O(n^(1-eta)). Para a<=T, (a,pq)=1 automaticamente; mantenha (a,Q)=1. Expanda coprimalidade por e|rad Q, com peso mu(e). A soma truncada é exatamente

    sum_{a<=T,(a,Q)=1} mu(a) sum_{e|rad Q} mu(e)
      sum_{p,q>n^(1/4), (pq,Q)=1,pq in I} alpha(p)gamma(q)
        sum_j W(a² e p q j).

Ponhamos b=a²e. Por Poisson, para d=pq,

    sum_j W(b d j) = H/(bd) sum_{h in Z}
                       what(hH/(bd)) exp(-2pi i h X/(bd)).

O modo zero, restaurando a>T, tem erro O(H log² n/T) porque sum_{p,q}1/(pq)<=O(log² n) e sum_{e|rad Q}1/e<=1+log Q (um log adicional é inócuo). A constante de Euler é (phi(Q)/Q) sum_{(a,Q)=1} mu(a)/a²=delta(Q). Retirar p=q e substituir 1/(pq) por 1/[(p+1)(q+1)] custa O(H n^-1/4 log² n), por sum_{m>n^1/4}1/m²<<n^-1/4, e 1-(1+1/p)^-1(1+1/q)^-1<=1/p+1/q. Isso dá precisamente o termo principal indicado; a diferença de densidade foi estimada. Todas as caudas desta seção são O(n^(1-eta)).

## 3. Lema bilinear sem truncagem de frequências

Separe d em blocos D<=d<=2D, D>=n, D<=n^(11/10), com o intervalo I incorporado (use blocos semiabertos para não duplicar extremos). Para qualquer subintervalo J do bloco, h inteiro não nulo, b>=1, considere

    S_h(J)=sum_{p q in J} alpha(p)gamma(q) exp(-2pi i h n²/(b p q))

com os mesmos cortes individuais e coprimalidade; repetições permitidas. Particione p,q em caixas diádicas [P,2P), [R,2R), permutando variáveis para P<=R. Em caixas não vazias PR~D, R>>sqrt D, P>>n^(1/4). Tome blocos de comprimento L=floor(n^(11/50)), logo L<P para n grande. Em cada bloco, Cauchy-Schwarz no lado longo remove seus coeficientes complexos. O segundo momento tem diagonal O(LR). Para p,p' distintos no bloco, Delta=|p-p'|>=1, a fase em r do lado longo é

    g(r)=-h n²/b (1/p-1/p')/r.

A segunda derivada tem módulo comparável a F Delta/R, F=|h|n²/(bD²). Os cortes de produto na correlação são interseções de intervalos; os cortes aritméticos individuais já foram incorporados aos coeficientes e o do lado longo foi removido por Cauchy-Schwarz. O teste de segunda derivada dá O(R[sqrt(F L/R)+1/sqrt(F R)]), inclusive em subintervalos. Conferido visualmente nesta rodada: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . A fase satisfaz as hipóteses com razão absoluta de comparabilidade.

Assim, após somar O(P/L) blocos (o último incompleto também obedece ao mesmo majorante),

    |S_h(J;P,R)| << PR [L^-1/2+(F L/R)^1/4+(F R)^-1/4].

Esta estimativa vale mesmo se uma parcela do lado direito superar a cota trivial; NÃO fixamos h nem descartamos as frequências h grandes antes de estimar. Esse detalhe evita a perda de potência da truncagem uniforme usada no nível curto.

## 4. Soma ponderada de todas as frequências

Ponha U=bD/H, que é >=1/3. Para f=w e f(v)=v w(v), a extensão por zero é C¹, com derivadas de ordem 3 integráveis por partes e possíveis saltos apenas na segunda derivada nos extremos. Três integrações por partes, incluindo os termos de fronteira da segunda derivada, dão |what(u)|+|what'(u)|<<min(1,|u|^-3) (what' é a transformada de -2pi i v w). A amplitude A_h(d)=H/(bd) what(hH/(bd)) tem supremo e variação total no bloco limitados por

    O(U^-1 (1+|h|/U)^-2).

De fato d A'_h(d) é a soma, a menos de sinais, de H/(bd) vezes what e u what', u=hH/(bd). Somação parcial aplica o lema da seção 3 em todos os subintervalos, com esse majorante. Para j=0,1/4,-1/4, temos

    sum_{h>=1} U^-1(1+h/U)^-2 h^j << U^j,

uniformemente para U>=1/3. Prova: se U>=1, separe h<=U e h>U, compare as respectivas potências por integração (j>-1 e j-2<-1); se 1/3<=U<1, as constantes permanecem limitadas.

Portanto a soma dos modos não nulos em uma caixa, usando U~bD/n e R>>sqrt D, é

    << D [L^-1/2 + (n L/(D sqrt D))^1/4 + (sqrt D/n)^1/4]
     = O(D n^-11/100 + D^(5/8) n^(61/200) + D^(9/8) n^-1/4).

O fator b CANCELA ao somar h ponderadamente, pois F na escala h~U é comparável a n/D. Não foi suposta uma economia uniforme por frequência. Os três expoentes máximos, para D<=n^(11/10), são respectivamente 0.99, 0.9925 e 0.9875. Somando O(log² n) caixas, O(log n) blocos D e no máximo n^(2eps) escolhas a,e, obtemos O(n^0.995) (expoentes com margem para logs). Isso é menor que O(n^(1-eta)). Juntando a seção 2 prova o enunciado. A convergência absoluta da expansão por Poisson e das majorantes acima justifica as somas em h sem truncagem.

A aritmética dos expoentes mostra ainda por que não se chega automaticamente a n^(4/3): com D=n^(1+s) e L=n^ell, os três expoentes são 1+s-ell/2, 5(1+s)/8+(1+ell)/4 e 9(1+s)/8-1/4. O primeiro e o segundo exigem ell>2s e ell<1/2-(5/2)s, logo s<1/9 nesta versão, mesmo sem o custo de a,e. Para s=1/10, ell=11/50 satisfaz ambas. Isto é um limite do majorante deduzido, NÃO uma impossibilidade matemática de métodos mais fortes.

## 5. Consequência e limites para o mecanismo de paridade

No contramodelo da Etapa 67, o suporte de semiprimos p q (produto = t) nunca contribui para uma incidência d in (n,n^(11/10)], e os primos da janela também não contribuem. Assim, se um triplo retirado possui um par p,q>n^(1/4) com n<pq<=n^(11/10), a alteração da nova incidência com pesos 1 é estritamente negativa; não pode ser compensada por outro termo nessa classe, pois todas as massas de triplos são retiradas. Se essa observação for preservada exatamente, nenhum triplo desse tipo pode ser retirado. Se preservada a menos de o(H/log n), a massa retirada de tais triplos é o(H/log n). Isso exclui uma subclasse concreta de mecanismos de compensação, com informação cuja escala de erro agora é controlada analiticamente. Não confundir preservação de uma incidência no contramodelo com a diferença entre seu valor real e a densidade prevista. A geometria dos demais triplos (inclusive próximos de p,q,r~n^(2/3)) continua fora do alcance; não se estima a capacidade residual, não se controla a contribuição de todos os setores pares. Não há nova cota superior para E_Q^sf/H estritamente abaixo de 2, nem melhoria da cota de quadrados próprios. O ganho é uma extensão comprovada do nível de observação, em vez de presumir a extensão falsa da Etapa 69.

## 6. Testes realmente executados

balanced_long_divisor_marginal_test.js, corpo de run executado em V8; publicação de sua representação textual. Não se alega execução Node separada. Foram verificadas 44928 identidades pontuais mu² por inversão quadrática contra marcação de múltiplos de quadrados, 6696 expansões ponderadas completas, 6696 expansões truncadas com coprimalidade, 13332 cortes geométricos exatos em BigInt e 14 agrupamentos com pesos assinados contra enumeração independente por fatores de t. 9 verificações de orçamento de expoentes. As expansões usam numerador inteiro de W e denominador H^4. Os testes finitos de truncagem usam T<=3 (não a faixa minúscula assintótica).

56 testes numéricos de Poisson com 10000 modos positivos: a transformada é avaliada por momentos de Beta(3,3) perto de zero e pela fórmula resultante de integrações por partes fora dessa faixa. O maior erro absoluto observado foi 8.011313348563827e-8; comparações com a cota explícita da cauda de Fourier mais tolerância de ponto flutuante 1e-9 passaram. Não são certificações rigorosas em aritmética intervalar. A primeira tentativa de execução falhou por sintaxe JavaScript de sinal antes de potência; corrigida antes de executar todos os testes relatados. Os testes não certificam a estimativa analítica de van der Corput ou o limiar.

|n|Q|pares ordenados distintos|M/H|densidade/H (termo principal normalizado)|erro (M-termo principal) log n/H|
|---:|---:|---:|---:|---:|---:|
|64|1|16|0.026183033|0.091681599|-0.272400877|
|64|30|4|0.000000000|0.009800412|-0.040758768|
|128|1|18|0.055242511|0.055108736|0.000649083|
|128|30|10|0.007129315|0.013276627|-0.029826945|
|256|1|50|0.063416418|0.075328107|-0.066052431|
|256|30|32|0.020360285|0.020499887|-0.000774121|
|512|1|126|0.076477678|0.095110172|-0.116235551|
|512|30|92|0.021698621|0.029484863|-0.048573107|
|1024|1|236|0.089422474|0.088973651|0.003111009|
|1024|30|236|0.034594509|0.037072354|-0.017175119|
|4096|1|1080|0.092910472|0.097631916|-0.039271872|
|4096|30|1080|0.034035678|0.040679965|-0.055265629|
|16384|1|5146|0.111433190|0.109333834|0.020372282|
|16384|30|5146|0.048854425|0.045555764|0.032010409|

Q=30 nas escalas testadas serve apenas como diagnóstico fora da faixa Q<=n^eps. Os dados de densidade usam ponto flutuante. Sem revisão independente, certificação Lean, limiar efetivo ou reivindicação de novidade científica. Legendre e RH continuam em aberto. Sem force, merge, PR, build remoto oneroso ou gastos externos solicitados.
