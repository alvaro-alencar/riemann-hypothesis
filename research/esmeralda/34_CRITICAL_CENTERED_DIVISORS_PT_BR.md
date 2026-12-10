# Etapa 34 — Poisson no corte crítico e cancelamento de fases recíprocas por Kátai

10/12/2026. Continuação da Etapa 33, commit be7f5ffa1f77696e34ae6c43319e6771825e7c13, branch audit/esmeralda-riemann-etapa22. Demonstração em texto, incondicional, usando resultados clássicos. Não é prova de Legendre, RH ou reivindicação de originalidade. A contribuição nova neste percurso é obter uma assíntota PONTUAL para um divisor-somatório logarítmico centrado, até o corte n (não n^(1-epsilon)). O somatório contém também compostos; não é uma estimativa pontual de Lambda.

## 1. Enunciado

Sejam X=n², H=2n+1, b=(n+1)², W_n(x)=w((x-X)/H), onde w é não negativa, de integral 1, suportada em [0,1], com w,w' nulos nos extremos e segunda derivada limitada por partes, por exemplo w(v)=30v²(1-v)². Fixe um inteiro Q>=1, independente de n. Seja lambda a função de Liouville. Defina, para l na janela aberta,

    A(l)=sum_{d|l,d<=n} lambda(d) log(l/d²),
    A0(l)=sum_{d|l,d<=n} lambda(d),
    C_Q=zeta(2) prod_{p|Q}(1-p^-2).

Afirmamos, incondicionalmente,

    A_Q(n):=sum_{(l,Q)=1} W_n(l) A(l) = 2 C_Q H + o_{Q,w}(H),
    sum_{(l,Q)=1} W_n(l) A0(l) = o_{Q,w}(H).

As somas em l estão no suporte de W_n. O limite é sobre todos os inteiros n, não quase todos. Não há uniformidade em Q crescente, nem foi determinado um limiar efetivo. Para Q=1, o termo principal da primeira identidade é 2 zeta(2) H. A centralização log(l/d²), em vez de log(l/d), é essencial: evita multiplicar um erro qualitativo o(n) por log n na faixa crítica d~n.

## 2. Lema de ortogonalidade para uma família triangular de fases

Se f é multiplicativa com |f|<=1, beta real fixo não nulo, e 0<eta<1 fixo, então

    sup_{eta<=u<=1} |sum_{eta n<=d<=u n} f(d) e(beta n²/d)| = o(n),

onde e(t)=exp(2 pi i t). A prova é uma aplicação triangular do argumento de Kátai, aqui reproduzido para justificar a uniformidade, e não a aplicação direta de um enunciado para uma sequência fixa.

Seja a_n(d)=1_{eta n<=d<=u n} e(beta n²/d), estendida por zero. Para primos fixos p!=q, a correlação

    sum_{m<=n} a_n(pm) conj(a_n(qm))

é uma soma sobre um intervalo de m comparável a n (as constantes dependem de p,q,eta) com fase beta n²(1/p-1/q)/m. A segunda derivada tem módulo comparável a 1/n e sinal constante. Pelo teste de segunda derivada de van der Corput, o módulo da correlação é O_{p,q,beta,eta}(sqrt n), inclusive para intervalos parciais e uniformemente em u. Se o intervalo for vazio, a correlação é zero.

Escolha primeiro um conjunto FINITO P de primos, ponha S=sum_{p em P}1/p, omega_P(d)=sum_{p em P}1_{p|d}. Contar múltiplos de p e pq dá

    sum_{d<=n} (omega_P(d)-S)^2 <= n S+O_P(1).

Por Cauchy-Schwarz,

    S sum_{d<=n} f(d)a_n(d)
      = sum_{p em P} sum_{m<=n/p} f(pm) a_n(pm)
         + O(n sqrt(S)+o_P(n)).

Substituir f(pm) por f(p)f(m) custa O(n sum_p p^-2)=O(n), pois só há diferença quando p|m; se f é completamente multiplicativa não há esse erro. Estenda as somas internas até n pelo suporte e aplique Cauchy-Schwarz em m. A diagonal do quadrado da soma sobre p é <=n S, e as parcelas distintas são O_{P,beta,eta}(sqrt n). Logo a soma dupla tem módulo <=n sqrt(S)+o_{P,beta,eta}(n). Dividindo por n S e tomando limsup em n, a cota é O(S^-1/2+S^-1). Por fim aumente P, usando a divergência da soma dos recíprocos de primos. Isso prova o lema. Todos os limites e supremos foram tomados na ordem indicada.

O mesmo resultado vale com uma amplitude suave a_n^*(d) cujo supremo e variação total em [eta n,n] sejam O(1), pela soma parcial e a uniformidade em u. Não se reivindica uma taxa quantitativa de decaimento.

Referências: V. Bergelson et al., A generalization of Kátai's orthogonality criterion with applications, https://doi.org/10.3934/dcds.2019108 ; N. Elkies, Exponential sums III: the van der Corput inequalities, Math 229, https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf , desigualdade II na primeira página. O texto do PDF foi recuperado; a ferramenta de screenshot retornou erro de acesso. O lema triangular foi demonstrado acima, sem depender de uma afirmação de uniformidade não contida nessas fontes.

## 3. Poisson centrada até d=n

Ponha lambda_Q(d)=lambda(d) 1_{(d,Q)=1}. É uma função completamente multiplicativa de módulo <=1, com Q fixo. A soma de interesse é

    A_Q(n)=sum_{d<=n} lambda_Q(d)
                sum_{(m,Q)=1} W_n(dm) log(dm/d²).

Use 1_{(m,Q)=1}=sum_{e|Q,e|m} mu(e), escreva m=e j, e denote

    g_{n,d}(v)=w(v) log((X+H v)/d²), 0<=v<=1,
    ghat_{n,d}(t)=integral_0^1 g_{n,d}(v) e(-t v) dv.

Poisson dá, para cada e|Q,

    sum_j W_n(de j) log(de j/d²)
      = (H/(de)) sum_{h em Z} e(-h X/(de)) ghat_{n,d}(hH/(de)).

Somam-se somente j positivos no suporte físico. A série de Fourier é absolutamente convergente: w,w' anulam-se nos extremos. Em todo d<=n, a função log do peso é 2 log(n/d)+log(1+H v/X); as duas derivadas em v da última parcela são O(1/n). Logo, por duas integrações por partes,

    |ghat_{n,d}(t)| <<_w (log(n/d)+1/n) min(1, |t|^-2),

com a convenção min=1 em t=0. Assim a soma dos modos h!=0 para um d,e, incluindo H/(de), tem módulo

    <<_w (de/H)(log(n/d)+1/n).

Para d<=eta n, e|Q fixo, somar a cota dá O_{Q,w}(n eta²(1+log(1/eta))+log n), para eta fixo. Isto segue por comparação com a integral de d log(n/d); o erro de discretização o(n) é suficiente. Portanto a faixa curta pode ser tornada arbitrariamente pequena relativamente a H deixando eta->0 depois do limite.

Para eta n<=d<=n, os modos |h|>K custam O_{Q,w,eta}(n/K), pela mesma estimativa com a cauda de sum h^-2. Para cada h!=0 fixo e e|Q, a amplitude

    a_n^*(d)=(H/(de)) ghat_{n,d}(hH/(de))

tem supremo O_{Q,w,eta,h}(1) e derivada O_{Q,w,eta,h}(1/n) em [eta n,n]. Isto vem de diferenciar a integral: H/d é limitado, log((X+Hv)/d²) é limitado, e as derivadas em d das fases internas e dos pesos são O(1/n). Sua variação total é limitada. A fase externa tem beta=-h/e!=0 fixo. O lema da seção 2 aplicado a lambda_Q dá soma o(n) para cada modo fixo. Primeiro deixe n->infinito com eta,K,Q fixados, depois K->infinito e eta->0. Conclui-se que todos os modos não nulos juntos contribuem o_{Q,w}(H).

Para A0, o mesmo argumento usa g_{n,d}=w sem a parcela logarítmica; a cota de modos não nulos é O(de/H). A região d<=eta n custa O_Q(n eta²+1), e o lema continua válido. Logo os modos não nulos também contribuem o(H) nesse caso.

## 4. Frequência zero incondicional

Ponha rho_Q=phi(Q)/Q. O modo h=0 de A_Q é

    rho_Q sum_{d<=n} lambda_Q(d)/d * [J_n-2H log d],
    J_n=integral W_n(x) log x dx=2H log n+O_w(H/n).

Usamos a estimativa incondicional clássica de Mertens

    M(y)=sum_{d<=y} mu(d) << y exp(-c sqrt(log y))

para algum c>0 e y grande, proveniente da região livre de zeros clássica. Referência: On some effective results involving zeros of the Riemann zeta function, Bulletin of the Australian Mathematical Society, https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/on-some-effective-results-involving-zeros-of-the-riemann-zeta-function/8D885EAF542CEA62250CDF37719DC7B0 , trecho sobre a soma de Möbius recuperado. Basta essa forma clássica, não precisamos do expoente 3/5 de Korobov-Vinogradov.

Por lambda=mu*1_square, separar a<=y^(1/4) e a>y^(1/4) em sum_{a<=sqrt y} M(y/a²) dá a mesma estimativa para a soma de lambda (com outro c>0), usando no segundo trecho a cota trivial y sum_{a>y^1/4} a^-2=O(y^3/4). Por lambda_Q=lambda*1_{d|rad(Q)}, identidade verificada nas potências de primos, a estimativa vale para lambda_Q com constantes de Q fixo. Por soma parcial, as caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d são O_{A,Q}((log n)^(-A)) para cada A fixo. Isso também justifica convergência uniforme das séries e de suas primeiras derivadas em s real >=1.

A série de Dirichlet, em Re(s)>1, é

    F_Q(s)=zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s).

No ponto 1, F_Q(1)=0 e F'_Q(1)=zeta(2) prod_{p|Q}(1+1/p), porque (1/zeta)'(1)=1. Assim

    sum_{d>=1} lambda_Q(d)/d=0,
    sum_{d>=1} lambda_Q(d) log d/d=-zeta(2) prod_{p|Q}(1+1/p).

O modo zero de A_Q vale 2 rho_Q H F'_Q(1)+o(H)=2 C_Q H+o(H). Para A0, o modo zero é simplesmente H rho_Q sum_{d<=n}lambda_Q(d)/d=o(H). Combine com os modos não nulos da seção 3. Não usamos RH nem uma estimativa em média de janelas.

## 5. Limite científico

A soma centrada A_Q não é a massa de primos. Na próxima etapa a relação com lambda*log separa a contribuição de paridade ímpar (que contém Lambda e quadrados próprios) e a contribuição assinada de paridade par. Não se obtém uma cota inferior de primos apenas da presente assíntota. A originalidade frente à literatura de pesos de Selberg e ortogonalidade de multiplicativas não foi examinada exaustivamente. As provas e estimativas de entrada são em texto, sem certificação Lean.

Testes reais e hash registrados na Etapa 35. Main e prova upstream preservadas.
