# Etapa 62 — Marginal pontual dos primos curtos e certificado sem marginal longa circular

11/12/2026. HEAD inicial e60a4a93b49bb33d9af8c47aad1606599b0a764a; Etapas 34–35, 38, 49–50, 59–61 consultadas. Resultado incondicional quanto a RH, em texto, sem reivindicação de prioridade. O avanço é uma informação pontual de escala de contagem de primos, obtida sem contar primos na própria janela, e a exclusão de uma classe ampliada de contramodelos que antes conservava três momentos. Não se prova Legendre.

## 1. Marginal dos divisores primos curtos: resultado pontual

Use X=n², H=2n+1, B=(n+1)², W(t)=w((t-X)/H), com w da Etapa 34 (em particular w(v)=30v²(1-v)² em [0,1], zero fora). Q fixo, rho_Q=phi(Q)/Q. Para qualquer intervalo real I contido em [2,n], ponha

    K_I(t)=sum_{p primo, p in I, p|t} 1,
    K_{Q,I}(n)=sum_{X<t<B, (t,Q)=1} W(t) K_I(t).

Então, uniformemente em I,

    K_{Q,I}(n)=rho_Q H sum_{p in I, p∤Q} 1/p + o_{Q,w}(H/log n).

Em particular K(t)=K_[2,n](t) conta todos os divisores primos distintos até sqrt(t), pois n<sqrt(t)<n+1. Não é a contagem de primos na janela: calcula-se a marginal por divisibilidade por primos até n, e não por testes de primalidade de t. A mesma uniformidade permite somação parcial com log p, dando erro o(H) no correspondente momento logarítmico. Não há uniformidade em Q crescente.

### Prova

Para p∤Q, expandir a condição coprima do cofator por e|Q, mu(e), e aplicar Poisson à função W:

    sum_{p|t,(t,Q)=1} W(t)
      = sum_{e|Q} mu(e) (H/(ep))
            sum_{h in Z} e(-h X/(ep)) what(hH/(ep)),

com e(u)=exp(2 pi i u) na fase (a letra e no índice é o divisor de Q) e what a transformada de Fourier de w. O modo zero é rho_Q H/p. Pelo decaimento |what(u)| << min(1, |u|^-2), a soma absoluta dos outros modos, para cada p e divisor e, é O_w(ep/H). Para p<=eta n, eta>0 fixo, a soma sobre primos é O_Q,w(eta² n/log n) quando n tende a infinito, usando pi(y)<<y/log y. Para p>eta n, os modos |h|>T custam O_Q,w(n/(T log n)), pela cauda de sum h^-2.

Para cada h!=0 fixo e divisor e fixo, a fase é beta n²/p com beta=-h/e. Aqui NÃO aplicamos Kátai ao indicador dos primos. Usamos Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Theorem 9, p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf (enunciado e páginas 33–35 conferidos visualmente). Para k=2 e 0<y<=x^(3/5)/5, y<=y'<=2y, o teorema majoriza sum_{y<d<=y'} Lambda(d)e(x/d) por

    (50/3)y (x/y^(5/2))^(1/12) (log(16y))^(11/4).

Tome x=|beta| n² e y comparável a n, com constantes dependentes de eta. A condição y<=x^(3/5)/5 vale para n suficientemente grande. O resultado é O_{eta,beta}(n^(23/24) log^(11/4)n), uniformemente em extremos parciais. Para beta<0, conjugue. Retirar as potências próprias de primos custa O(sqrt(n) log² n); somação parcial por 1/log p dá o(n/log n) para o indicador de primo. A exclusão de primos de Q é inócua. Cobrir [eta n,n] por um número finito de blocos diádicos fornece a uniformidade requerida. A amplitude H/(ep) what(hH/(ep)) tem supremo e variação total O_{eta,h,Q,w}(1); nova somação parcial preserva o(n/log n). Primeiro n->infinito, depois T->infinito e eta->0. Todas as estimativas são uniformes em I; isto prova o enunciado.

A fonte Saffari–Vaughan, On the fractional parts of x/n and related sequences II, 1977, Theorem 10, p.7, https://www.numdam.org/article/AIF_1977__27_2_1_0.pdf, também foi conferida visualmente. Sua faixa y>x^(6/11+epsilon) NÃO cobre diretamente y~sqrt(x), mesmo a melhoria indicada para a hipótese de densidade conserva epsilon. A escolha de Granville–Ramaré evita esse erro de escala.

## 2. Consequência para a marginal longa logarítmica, incluindo potências

Defina

    B_Q(n)=sum_{X<t<B,(t,Q)=1} W(t) sum_{p>n,p|t} log p.

Cada t tem no máximo um primo >n (e ele ocorre com expoente 1), pois dois fatores >=n+1 implicariam t>=B. A identidade log t=sum_{p^k|t} log p dá

    B_Q(n)=rho_Q H [2 log n - sum_{p<=n,p∤Q} log p/(p-1)] + o_{Q,w}(H).

Prova: a marginal dos primos curtos ponderada por log p é calculada pela seção 1. Para potências p^k<=n, k>=2, a contagem ponderada de múltiplos coprimos de Q é rho_Q H/p^k+O_{Q,w}(1), pela soma em progressões, se p∤Q. Há O(sqrt(n)log n) tais potências, logo o erro após log p é o(H). Para p^k>n, k>=2, até D=n^(4/3), há O(n^(2/3) log n) potências, cada uma com O(1) múltiplos na janela. Acima de D, escreva t=m p^k; m<=B/D=O(n^(2/3)). Para cada m,k, a faixa de bases p é ((n/sqrt(m))^(2/k),((n+1)/sqrt(m))^(2/k)), de comprimento <=1 para n grande (derivada da potência com expoente <=1 e argumento >=1). Há O(log n) expoentes; a contribuição total das duas faixas é O(n^(2/3)log² n)=o(H), inclusive com pesos W e repetições de representações. A cauda correspondente da série sum_{p,k>=2} log p/p^k tende a zero por convergência absoluta. Assim somam-se todas as potências dos primos curtos, sem descartar os fatores repetidos indevidamente. Por Poisson com Q fixo, sum_{(t,Q)=1} W(t)=rho_Q H+O_{Q,w}(1/H); log t=2log n+O(1/n). Subtraia a marginal curta total de sum W(t)log t. Isto prova a fórmula.

É uma estimativa pontual da marginal longa PONDERADA por log p, não de L(t)=1_{P+(t)>sqrt(t)}. Dividir simplesmente por log n ou 2 log n só fornece um intervalo de possíveis valores da contagem longa, pois o logaritmo do primo longo varia por fator próximo de 2. Não se pode invocar esta fórmula como estimativa pontual de L da Etapa 61.

## 3. Certificado que detecta o contramodelo da Etapa 60 usando a marginal curta

Considere o bloco X0=N²<t<4X0, excluídos quadrados, W(t)=w(v(t)) com o mesmo kernel fixo, C=sum_{primos}W(t). A e A0 são os coeficientes centrados anteriores. Denote Delta F=sum W(t)(b(t)-1)F(t). Permita b em [0,2], b=0 nos primos, b=1 exceto nos primos, semiprimos distintos com menor primo >n^(1/4), triplos equilibrados e triplos desequilibrados de primos distintos (n=floor sqrt(t)). Os triplos podem ter qualquer menor fator. Os pesos podem depender da janela e de t.

O novo certificado dual é

    D_X0(t) = A(t)/log X0 - 3/5 + (3/10) K(t) + (3/20) A0(t).

Nos primos, K=0,A0=1,A=log t, logo D_X0>=11/20.
Nos semiprimos pq distintos, K=1,A0=0,A=2log p, logo D_X0=2log p/log X0-3/10.
Nos triplos equilibrados K=3,A0=-2,A=0, logo D_X0=0.
Nos triplos desequilibrados K=2,A0=0,A=0, logo D_X0=0.

Em contraste com a Etapa 59, o certificado anula AMBOS os setores de triplos. Para toda janela J e W>=0, vale a desigualdade FINITA

    sum_{t in J} W(t)(b(t)-1)D_X0(t)
      <= -sum_{primos in J} W(t)D_X0(t)
         +sum_{semiprimos admissiveis in J} W(t)|D_X0(t)|.

Não há hipótese de distribuição nessa desigualdade. Para o bloco macroscópico, a integral de capacidade dos semiprimos é exatamente a da Etapa 59, com a mesma prova e o mesmo certificado racional:

    D=integral_{1/8}^{1/2} |2u-3/10| du/[u(1-u)]
      = (3/10)log(9/25)+(17/10)log(289/175),
    g=11/20-D>3/1000.

Usando o resultado de transferência de fase das Etapas 58–59 (e Tolev para C~3X0/log X0, já utilizado nas etapas anteriores), obtemos

    Delta(A/log X0) - (3/5)Delta(1) + (3/10)Delta K
                   + (3/20)Delta A0 <= -(g+o(1)) C.

Logo se Delta A=o(X0), Delta 1=o(C), Delta A0=o(C),

    limsup Delta K/C <= -(10/3)g = -0.012353867... .

Assim nenhum contramodelo dessa classe preserva os quatro momentos. Em particular o contramodelo explícito da Etapa 60 tem Delta K/C -> -delta, delta=log(7)/(2log(7/4))-3/2=0.2386126..., pois o deslocamento de contagem nos triplos neutros é -delta C. A diferença não pode ser escondida no erro da seção 1: somar o erro pontual uniforme em n do bloco fornece o(N²/log N)=o(C). Para Q fixo, todas as modificações rugosas são coprimas com Q para N grande; Q=1 já basta para excluir a classe definida. Para triplos não rugosos não reivindicamos a mesma conclusão para Q>1.

O ganho em relação às Etapas 60–61 é que K é uma marginal aritmética calculável pontualmente sem acesso à contagem de primos da janela. O certificado é agregado, e não exclui perturbações nos setores de quatro ou mais fatores ou nos semiprimos de menor fator pequeno. Não há estimativa pontual suficiente de E_Q.

## 4. Testes executados

Código short_prime_marginal_test.js, executado em V8 antes da publicação. Fatoração segmentada de 9 janelas n=32,64,128,256,512,1024,4096,16384,65536; 176064 inteiros reconstruídos; 70787 verificações de K=omega-L nos setores livres de quadrados de até três fatores; 135 comparações exatas (três bandas de primos, soma das potências e partição do peso aditivo). Q=1,30,210. O kernel foi avaliado exatamente como numerador inteiro 30 i²(H-i)² e denominador H^4 em BigInt; para a identidade logarítmica usou-se peso aditivo substituto p, não log p. A coluna longErrorScaled usa logaritmos reais e ponto flutuante. Resultados selecionados (erros com sinal):

| n | Q | (K_Q-termo principal) log(n)/H | (B_Q-termo principal)/H |
|---:|---:|---:|---:|
|128|1|0.004708819|0.032944167|
|128|210|0.089682693|-0.085800690|
|1024|1|-0.001150739|0.009153537|
|1024|210|-0.038230683|0.040229477|
|4096|1|0.000419647|0.001609782|
|4096|210|-0.016630078|0.015561648|
|65536|1|0.000602303|-0.000966032|
|65536|30|-0.001618770|0.001305163|
|65536|210|-0.000195217|0.000131557|

O script não certifica a estimativa de Granville–Ramaré, a integral da Etapa 59, nem um limiar de Legendre; os testes de aproximação não são monotônicos e não são prova assintótica. A faixa de fatoração segmentada final termina em 65537², sem crivo integral até esse valor.

## 5. Decisão e limites

Troca deliberada da marginal longa não ponderada por marginais curtas de primos, cujo erro pontual já está abaixo da escala necessária. O próximo alvo é um certificado dual para os demais setores rugosos com funções de K_I para diferentes bandas, aproveitando a uniformidade em I, ou um contramodelo que preserve essas marginais. Não confundir Q fixo com o corte móvel n^(1/4). Não se deduz a presença de primos de uma média de divisores curtos. Não há prova de Legendre/RH, revisão independente, formalização Lean ou reivindicação de originalidade. Sem merge, PR ou build remoto solicitado.
