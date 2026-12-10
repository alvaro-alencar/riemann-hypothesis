# Etapa 41 — Crivo de módulo crescente para a soma corrigida de Liouville

10/12/2026. Base 47300fa949f72f074d2bde2b34cbca1e9ae94e26 (Etapa 40). Resultado em texto incondicional, sujeito a revisão independente. Não é demonstração de Legendre ou RH nem reivindicação de originalidade. O ganho desta rodada é explicitar a dependência no módulo Q que estava fixo nas Etapas 34–40: podemos retirar, em soma ASSINADA, todos os inteiros com algum fator primo até uma fronteira que tende ao infinito. Não se obtém a cota superior necessária para a parcela restante.

## 1. Enunciado

Sejam X=n², H=2n+1, b=(n+1)², w(v)=30v²(1-v)² em [0,1], zero fora, W_n(t)=w((t-X)/H). Ponha L=log log n, T=floor((log n)^24). Mantemos

    A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²),
    C(t)=sum_{a²|t} mu(a) A(t/a²),
    C_Q^*(n)=sum_{(t,Q)=1} W_n(t) C(t),
    E_Q^*(n)=sum_{(t,Q)=1,lambda(t)=1} W_n(t) C(t),
    S_Q(n)=sum_{(t,Q)=1} W_n(t) Lambda(t),
    G(Q)=prod_{p|Q}(1+p^(-1/2)).

Todas as somas em t usam o suporte de W_n. Provamos, com constante absoluta (kernel fixado), uniformemente em todos os inteiros 1<=Q<=log n,

    C_Q^*(n)=2H+O(H G(Q)/sqrt(L)).

O enunciado só é útil como assíntota quando G(Q)=o(sqrt(L)). A identidade S_Q+E_Q^*=C_Q^* é exata pela Etapa 40. Q pode depender de n e não precisa ser livre de quadrados. O resultado não permite trocar o erro uniforme por o(H) para todo Q<=log n sem condição adicional.

## 2. Dependência uniforme do modo zero

Para a<=T, (a,Q)=1, escreva U=n/a, X_a=U², H_a=H/a², F_a(Q)=sum_{(t,Q)=1} W_n(a²t) A(t). O corte divisor é d<=floor(U), pois não existe inteiro estritamente entre n/a e (n+1)/a. A multiplicativa lambda_Q= lambda * 1_{d|rad(Q)}, como na Etapa 34, é completamente multiplicativa de módulo <=1.

Se y>=U, pela estimativa clássica de Mertens para a soma de lambda (Etapa 34), e k|rad(Q) implica k<=log n, temos uniformemente

    |sum_{d<=y} lambda_Q(d)|
      <= sum_{k|rad(Q)} |sum_{m<=y/k} lambda(m)|
      << y (log n) exp(-c' sqrt(log y)).

Com efeito log(y/k)>= (1-o(1))log y, pois y>=n/(log n)^24, e sum 1/k<=Q<=log n. A mesma cota vale para y>=U/2. Pela soma parcial, para cada A fixo as caudas a partir de U de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d são O_A((log n)^(-A)), com constante independente de a,Q. O produto de Euler para cada Q é F_Q(s)=zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s); as séries em s=1 e suas derivadas convergem pela estimativa anterior (Q fixado para definir a série; o erro de truncamento é uniforme).

Depois da inclusão-exclusão em m, o modo zero de Poisson, somado sobre e|Q com peso mu(e), vale

    H_a rho_Q sum_{d<=U} lambda_Q(d)/d [J_a-2log d]
       =2 c_Q H_a + O_A(H_a(log n)^(-A)),

onde J_a=integral w(v)log(X_a+H_a v)dv, rho_Q=phi(Q)/Q e c_Q=zeta(2)prod_{p|Q}(1-p^-2). Usamos J_a=2log U+O(1/n), rho_Q<=1 e uma potência de cauda A+2 para absorver log U. Nenhuma constante implícita depende de Q. A igualdade rho_Q F'_Q(1)=c_Q é exata.

## 3. Separar o parâmetro e antes de estimar os modos

Na inclusão-exclusão em m, trate cada divisor e|Q com mu(e)!=0 separadamente, escrevendo m=e j. Defina

    Y=H_a/e, Z=X_a/e, g_d(v)=w(v)log((X_a+H_a v)/d²).

Poisson fornece o termo externo sum_{d<=U} lambda_Q(d) sum_h a_h(d) exp(-2pi i h Z/d), com a_h(d)=Y/d ghat_d(hY/d). O fator e não deve ser escondido numa constante O_Q. Para d~R, L_R=1+|log(U/R)| e x=R/Y, as integrações por partes da Etapa 40, uniformes em a,e,Q, dão

    sup|a_h|+var(a_h) << x^-1 L_R(1+|h|/x)^(-2),
    sum_{h!=0} sup|a_h|² << V_R=L_R² min(x²,x^-1).

De fato H_a/X_a=H/n², de modo que as derivadas em v da parcela logarítmica adicional são O(1/n), sem dependência em e. As derivadas em d dos pesos e das frequências internas são as da Etapa 39, com H substituído por Y. O termo de fronteira da terceira integração por partes é finito, pois w e w' se anulam.

Para d<=Y/(log n)^2, o limite absoluto por d dos modos não nulos é O((d/Y)(1+log(U/d))). Somando, obtemos O(Y(1+L)/(log n)^4), pois U/Y=ae n/H<= (log n)^25, e Y/(log n)^2 tende uniformemente ao infinito. Para a cauda |h|>K, K=floor((log n)^80), o limite por d é O((d/Y)(1+log(U/d))/K). Somar até U dá O(U²/(YK))=O(ne/K).

Nos blocos restantes, R>=c n/(log n)^51 e R<=n, Y e Z satisfazem Y=n^(1+o(1)), Z=n^(2+o(1)) uniformemente; explicitamente Y>=2n/(log n)^49 e Z>=n²/(log n)^49. Todas as ocorrências de n^o(1) nesta prova são fatores polilogarítmicos com expoentes absolutos.

## 4. Kátai conjunto: uniformidade em e

Escolha P=floor(n^(1/16)) e os primos K<p<=P, cuja soma dos recíprocos S é ~L por Mertens. Seja z(d) a soma de modos truncados 0<|h|<=K com suporte no bloco. Ao expandir a correlação z(pm) conj(z(qm)), o suporte exige p/q em [1/2,2] e m~R/p. A fase é -Z(h/p-k/q)/m. Se p!=q, hq=kp é impossível porque p>K>=|h|>0; se p=q, só h=k ressoa. Para a energia não dilatada tome p=q=1.

Quando hq-kp!=0, o módulo da segunda derivada é comparável a Z |hq-kp| p/R³, com constante absoluta. O teste de segunda derivada de van der Corput dá

    << sqrt(Z |hq-kp|/(pR)) + R^(3/2)/sqrt(Z |hq-kp|p)
    = O(n^(1/2+o(1))),

pois 1<=|hq-kp|<=3Kp. A soma parcial com os pesos, de supremo e variação total polilogarítmicos, e a soma de O(K²) pares preservam essa ordem. Os modos ressonantes dão a energia V_R. Assim, uniformemente,

    sum_d |z(d)|² << R V_R + O(n^(1/2+o(1))),
    sum_m |z(pm)|² << (R/p) V_R + O(n^(1/2+o(1))),
    |sum_m z(pm) conj(z(qm))| << n^(1/2+o(1))  (p!=q).

Aqui R V_R>=n^(1-o(1)) em todos os blocos considerados: x=R/Y é limitado acima e abaixo por potências de log n, L_R>=1. A variância de omega_P(d)=sum_{K<p<=P}1_{p|d} em d<=2R é O(RS+P²+PS)=O(RS), pela expansão e contagem de múltiplos, como nas Etapas 39–40. Cauchy-Schwarz e a multiplicatividade completa de lambda_Q dão

    S sum_d lambda_Q(d) z(d)
      = sum_m lambda_Q(m) sum_p lambda_Q(p) z(pm)
          + O(R sqrt(S V_R)).

O quadrado da norma da soma interna é O(R S V_R + P² n^(1/2+o(1)))=O(R S V_R), já que P²<=n^1/8. A segunda aplicação de Cauchy-Schwarz (m<=2R) e a divisão por S dão O(R sqrt(V_R/L)). Não se pressupõe independência estatística dos sinais nem uma versão de Kátai uniforme em parâmetros não verificados.

Nos blocos R<=Y, a soma geométrica de R sqrt(V_R) é O(Y(1+log(U/Y))) se U>=Y, que é O(sqrt(UY)); se U<Y, é O(U²/Y)<=O(sqrt(UY)). Nos blocos Y<=R<=U, é O(sqrt(UY)) pela soma de sqrt(RY)(1+log(U/R)) ao descer diadicamente de U. Logo a contribuição conjunta dos modos não nulos para este a,e é

    O( sqrt(UY)/sqrt L + Y(1+L)/(log n)^4 + ne/K )
    = O( n/(a^(3/2) sqrt(e L)) + H(1+L)/(a² e(log n)^4) + ne/K ).

A economia 1/sqrt(e) é essencial para a soma sobre os divisores do módulo. Referências consultadas nesta rodada: Bergelson et al., DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108 (critério clássico; demonstramos sua forma triangular ponderada diretamente); Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf (página verificada visualmente). Estimativas clássicas de Mertens e PNT são as utilizadas nas Etapas 34 e 38.

## 5. Inversão e orçamento uniforme final

Pela Etapa 40, a cauda a>T da inversão quadrática é limitada em módulo, mesmo sem restrição de coprimalidade, por

    O(H(log n)^(-7/2)+n^(5/6)(log n)^(17/2)).

Reverificação: o número de representações a²m na janela com a>T é O(H/T+n^(2/3)); a contribuição por inteiro é <=tau(t)^2 log b. Shiu para tau^4 (função multiplicativa, tau(p^k)^4<=(16)^k, tau(t)^4<<_epsilon t^epsilon) dá sum tau^4<<H(log n)^15. Cauchy-Schwarz conclui. Fonte: Nair e Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (página verificada visualmente, enunciado de Shiu). Não há dependência em Q nesse uso de Shiu.

Somando as cotas da seção 4 sobre a<=T e e|Q com mu(e)!=0, usamos

    sum_a a^-3/2 << 1,
    sum_{e|rad(Q)} e^-1/2 = G(Q),
    sum_{e|rad(Q)} e^-1 <= Q <= log n,
    sum_{e|rad(Q)} e <= Q² <= (log n)^2.

Os erros resultantes são O(H G(Q)/sqrt L + H(1+L)/(log n)^3 + n/(log n)^54). A soma de erros de frequência zero é O_A(H(log n)^-A). A cauda do termo principal é O(H/T), pois c_Q<=zeta(2), e a igualdade de Euler c_Q sum_{(a,Q)=1} mu(a)/a²=1 vale para cada Q (convergência absoluta). Todos os erros adicionais são o(H/sqrt L), e G(Q)>=1. Isso demonstra a proposição da seção 1.

## 6. Corolário: remoção de primos pequenos com fronteira crescente

Escolha z=floor((log L * log log L)^2/16) para n suficientemente grande, e Q_z=prod_{p<=z}p. O PNT dá log Q_z=theta(z)~z=o(L), logo Q_z<=exp(L)=log n. Por soma parcial a partir de pi(z)~z/log z,

    sum_{p<=z} p^-1/2 ~ 2 sqrt(z)/log z = (1/4+o(1))log L.

Portanto log G(Q_z)<=(1/4+o(1))log L, e a proposição dá

    C_{Q_z}^*(n)=2H+O(H L^(-1/4+o(1))).

A mesma conclusão vale para z=floor(c (log L * log log L)^2), qualquer constante 0<c<1/4, com expoente -1/2+sqrt(c)+o(1). Nenhuma taxa numérica efetiva é proposta.

A diferença S_1-S_{Q_z} é O_w(log n loglog n): nenhum primo dentro da janela divide Q_z, e as potências próprias dentro da janela têm expoente >=3, no máximo uma base por expoente, com log p<=log b/k. Subtrair as identidades exatas da Etapa 40 para Q=1 e Q=Q_z demonstra

    sum_{lambda(t)=1, P^-(t)<=z} W_n(t) C(t)
      = E_1^*(n)-E_{Q_z}^*(n)
      = O(H L^(-1/4+o(1))).

Aqui P^-(t) é o menor fator primo de t. Esta é a nova localização pontual da dificuldade: é possível excluir uma faixa crescente inteira de menores fatores primos, em soma assinada, e não apenas um conjunto fixo como Q=210. Se houver lacuna, a parcela corrigida de paridade par com todos os fatores >z ainda terá de ser 2H+o(H).

Não se afirma que cada fator primo pequeno tenha contribuição absoluta pequena, que os inteiros restantes sejam livres de quadrados, nem que se possa descartar o setor com seis fatores (Etapa 38). A fronteira z cresce extremamente lentamente e continua muito abaixo de qualquer potência de n. O limiar residual continua 2; a presente estimativa não prova que a soma assinada restante seja inferior a esse limiar. Próximo alvo: explorar a distribuição dos fatores dos inteiros rugosos e obter cancelamento adicional sem perder o sinal, ou provar uma obstrução quantitativa a este método. Legendre permanece em aberto.

## 7. Execução efetiva

Arquivo growing_roughness_test.js. O corpo da função run, publicado exatamente a partir de sua representação textual, foi executado nesta rodada em um ambiente JavaScript V8. O arquivo permite repetir a execução com node growing_roughness_test.js; não alegamos ter executado o comando Node separadamente. Foram aprovados 6/6 grupos de testes:

- inversao e projecao exatas ate 4000
- identidade de lambda_Q com convolucao finita
- inclusao-exclusao no intervalo reescalado
- identidade de Euler finita exata
- normalizacao da energia e dependencias em e
- fatoracao segmentada

As identidades de inversão, projeção, convolução, inclusão-exclusão e fatoração usam pesos aditivos inteiros; o produto local de Euler usa BigInt. O teste de energia e o produto em 1/sqrt(e) usam ponto flutuante com tolerância ou margem, não certificam os limites analíticos. As somas do relatório são flutuantes e a fatoração é inteira segmentada, sem crivo integral. Foram 24 configurações, quatro janelas e seis cortes ilustrativos z. Nenhum desses z é uma avaliação do corte assintótico acima para esses n. O extremo maior é 32769²=1073807361. Coluna ímpar inclui potências de primo de expoente ímpar; a projeção exata da Etapa 40 é testada separadamente.

|n|z|inteiros retidos|C_Q^*/H|E_Q^*/H|S_Q/H|
|---:|---:|---:|---:|---:|---:|
|512|1|1024|1.97003839|0.99005197|0.97998642|
|512|7|234|1.82624270|0.84625628|0.97998642|
|512|13|194|1.77935036|0.79936395|0.97998642|
|512|23|167|1.68690163|0.70691522|0.97998642|
|512|47|144|1.59842861|0.61844220|0.97998642|
|512|97|121|1.39617551|0.41618909|0.97998642|
|2048|1|4096|1.97759905|0.99002357|0.98757548|
|2048|7|937|1.95747145|0.96989597|0.98757548|
|2048|13|787|1.92632001|0.93874454|0.98757548|
|2048|23|671|1.85059034|0.86301486|0.98757548|
|2048|47|573|1.75563345|0.76805797|0.98757548|
|2048|97|493|1.63748238|0.64990690|0.98757548|
|8192|1|16384|1.99316273|1.05109470|0.94206803|
|8192|7|3744|1.97698541|1.03491739|0.94206803|
|8192|13|3140|1.96052539|1.01845736|0.94206803|
|8192|23|2681|1.92965683|0.98758880|0.94206803|
|8192|47|2274|1.87217425|0.93010622|0.94206803|
|8192|97|1980|1.77898614|0.83691811|0.94206803|
|32768|1|65536|1.99634994|1.00576323|0.99058672|
|32768|7|14980|1.98406547|0.99347876|0.99058672|
|32768|13|12572|1.97263236|0.98204565|0.99058672|
|32768|23|10723|1.95806852|0.96748181|0.99058672|
|32768|47|9093|1.92249914|0.93191243|0.99058672|
|32768|97|7893|1.86656835|0.87598163|0.99058672|

Não se extrapolam os valores para todos os n, nem se reivindica certificação Lean. A identidade de Euler foi testada na forma finita exata sum_{d|rad Q} mu(d)(rad Q/d)^2=prod_{p|Q}(p²-1), não a convergência infinita. Originalidade científica e revisão independente pendentes. Nenhum PR, merge, build remoto ou gasto externo iniciado; apenas a branch de auditoria é atualizada.
