# Etapa 93 — Economia de um logaritmo na fronteira de fatores pequenos pelo crivo de pares

12/12/2026. HEAD inicial confirmado 4f3f61e9a2150d4d1b526aa404cb3e8fd544690a (92), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 92,91,82,83,50,51,30 e consultada 76. Em vez de continuar a diminuir constantes das cotas em rugosidade fixa, voltamos à fronteira do menor fator (51), na qual a economia de log é real e vale mesmo SEM rugosidade. Combinamos o corte da 51 com a contagem de pares da 50, preservando o tamanho do cofator pequeno dentro da largura da banda. Não usa RH nem 65/77. A prova abaixo é em texto, sem revisão independente.

## 1. Enunciado e comparação

Sejam X=n²,H=2n+1,N=n+1,W(t)=30v²(1-v)², v=(t-X)/H na janela aberta e W=0 fora; A(t)=sum_{h|t}lambda(h)(log t-2log h)_+. Para r=2m>=4 fixo, defina B_r(n,delta;Q) como a soma W(t)|A(t)| sobre inteiros livres de quadrados t na janela, omega(t)=r, P^-(t)<=n^delta e (t,Q)=1.

Provamos, uniformemente em Q arbitrário, 0<delta<=b=1/(100r) e n suficientemente grande,

    B_r(n,delta;Q)/H
       <<_r delta (1+log(1/delta))^(r-4)
            + n^(-7/50) log^6(2n).                         (1)

Em 51 a potência era r-3. A nova economia de um fator log(1/delta) vale no termo principal da MAJORANTE; não se afirma economia igual da massa real. O resto algébrico é pior que o da 51, portanto podemos tomar o mínimo das duas cotas quando delta depende de n. Para r=4, a perda logarítmica desaparece: O(delta)+o(1); para r=6, passa de cúbica a quadrática. A estimativa vale para ambos os sinais de A, inclusive a contribuição positiva de seis fatores. O resultado é pontual em cada janela, não em média; as constantes dependem de r fixo. Se n^delta<2 a soma é vazia.

## 2. Corte único e suporte físico

Escreva t=p_1...p_r com primos distintos em ordem crescente e y=n^b. Se A(t)!=0 então p_r<sqrt(t): para p_r>sqrt(t) todos os divisores curtos pertencem a t/p_r e as somas de mu(d) e mu(d)log d sobre seus divisores se anulam porque r-1>=3. Igualdade p_r=sqrt(t) é impossível. A cota de cadeias 49/84 fornece |A(t)|<=K_r log p_1, K_r=2 binom(r-2,r/2-1). Retire o filtro Q apenas para majorar uma soma positiva.

Se d é o produto de TODOS os fatores <=y, seu número s de fatores satisfaz 1<=s<=r-2 para cada termo não nulo; r-1 fatores <=y teriam produto <n e implicariam p_r>sqrt(t). Temos d<=n^(bs). Para 1<=s<=r-3 reutilizamos o crivo de dimensão 1 da 51 com D=floor(y), G(D)=log D+O(1), no cofator P^-(t/d)>y. O termo principal dividido por H é

    <<_r sum_{s=1}^{r-3} (1/log n)
         sum_{p_1<...<p_s<=y,p_1<=n^delta} log p_1/(p_1...p_s).

Pelo argumento diádico em log p_1 da 51, isso é O_r(delta (1+log(1/delta))^(r-4)). O resto de crivo é O_r(n^(rb-1)log(2n)), pois cada d<=n^((r-2)b), D²<=n^(2b). Falta tratar s=r-2, que produzia o logaritmo extra da 51.

Neste último caso t=d p q, p=p_(r-1)<q=p_r. Como q<sqrt(t), necessariamente

    n/d < p <= N/sqrt(d),    q>p.                          (2)

De fato dp=t/q>sqrt(t)>n, e dp²<t<N². Portanto o primo menor do par está numa banda de largura LOGARÍTMICA

    log((N/sqrt(d))/(n/d)) = (1/2)log d + log(1+1/n).

Esta largura é dependente de d, não de b ou delta fixados globalmente. A perda da 51 veio de contar o cofator inteiro sem preservar (2). A etapa 50 usava a banda de dois grandes fatores, mas no majorante final substituía a largura por delta log n, uniforme em d. Aqui mantemos log d até a soma dos recíprocos.

## 3. Crivo de pares com largura dependente de d

Afirmamos, uniformemente para 2<=d<=n^(1/100) e para qualquer subintervalo J=(Y1,Y2] dentro da janela, de comprimento h',

    #{p,q primos, n/d<p<=N/sqrt(d), q>p, dpq in J}
        << h' log d/[d log² n] + n^(17/20)log^5(2n).        (3)

Sem condição de primalidade em d. Prova completa da adaptação: fixe R=n/d, B=N/sqrt(d), D=floor(n^(1/20)). Para inteiros q1,q2<=D², conte pares de inteiros positivos a,b com R<a<=B, q1|a,q2|b, dab in J, sem impor b>a. A soma de pisos é

    C(q1,q2)=sum_{R<a<=B,q1|a}
                    (floor(Y2/(d a q2))-floor(Y1/(d a q2))).

O termo real antes dos pisos é h' log(B/R)/(d q1 q2)+O(h'/(d q2 R)), e o último erro é O(1), pois R=n/d. Usamos soma harmônica em a=q1 j e q1<<R. Para as partes fracionárias, em blocos a~P com P>=R/2, P<=N, aplique a segunda derivada de van der Corput à fase f(j)=ell Y/(d q1 q2 j), Y=Y1 ou Y2. No intervalo j~P/q1, |f''| é comparável a ell Y q1²/(d q2 P³), com razão de comparabilidade absoluta. Assim a soma exponencial é

    << sqrt(ell Y/(d q2 P)) + sqrt(d q2 P³/(ell Y q1²))
    << sqrt(ell n) + n^(111/200)/sqrt(ell).

A última linha usa dP>=n/2, d<=n^.01, q2<=n^.1, P<=N e Y~n². Com corte de Erdős–Turán K=floor(n^(1/4)), a discrepância absoluta é O(n^(3/4)): N/K=O(n^.75), soma do primeiro termo dividido por ell é O(n^.625), soma do segundo é O(n^.555). Integrar indicadores de intervalos limita a soma centrada de partes fracionárias pela discrepância. Somar O(log n) blocos e os dois extremos produz, uniformemente,

    C(q1,q2)=h' log(B/R)/(d q1 q2)+O(n^(3/4)log(2n)).

Para e livre de quadrados <=D², expandir 1_{l|ab}=1_{l|a}+1_{l|b}-1_{l|a,b} em cada primo l|e dá densidade g(e)=prod_{l|e}(2/l-1/l²) e erro O(3^omega(e) n^(3/4)log(2n)). O crivo quadrático da etapa 30, com pesos lambda_i de suporte livre de quadrados i<=D, lambda_1=1 e |lambda_i|<=1, vale 1 nos pares de primos p,q>R>D e é não negativo nos demais. A identidade diagonal é sum lambda_i lambda_j g([i,j])=1/G_2(D), G_2(D)=sum_{e<=D} mu²(e) prod_{l|e}g(l)/(1-g(l)).

Revisão: com h(e)=mu²(e)prod g/(1-g), a forma é sum_{r} y_r²/h(r), y_r=sum_{r|i}lambda_i g(i), nos índices livres de quadrados. A inversão de y_r=mu(r)h(r)/G_2(D) dá lambda_i=mu(i)h(i)G_{2,i}(D/i)/(g(i)G_2(D)), em que G_{2,i} exclui fatores comuns a i. Incluir todos os produtos de divisores de i com esses índices prova |lambda_i|<=1. A convolução com tau(j)/j tem fatores locais (1+h(l)l^-s)(1-l^(-1-s))², coeficientes não constantes O(l^-2) e valor 1 em s=0. Portanto G_2(D)=(1/2)log² D+O(log(2D)), conforme 30.

A soma dos erros custa O(n^(3/4)D² log^5(2n))=O(n^(17/20)log^5(2n)), usando 3^omega([i,j])<=3^omega(i)3^omega(j) e sum_{i<=D}3^omega(i)<=sum tau_3(i)<<D log²(2D). Como log(B/R)=(log d)/2+O(1/n)<<log d para d>=2, o termo principal é O(h' log d/(d log² n)). Isso demonstra (3), sem usar distribuição de primos em intervalos curtos. Integração dos superníveis intervalares de W (integral 1) substitui h' por H no termo principal e conserva a ordem do erro.

## 4. Retenção do segundo peso logarítmico

Multiplique (3) ponderada por K_r log p_1 e some d livre de quadrados com s=r-2 primos <=y, p_1<=n^delta. Temos d<=n^((r-2)b)<=n^.01 e log p_1<=log n. Logo os restos divididos por H são O_r(n^(17/20+1/100-1)log^6(2n))=O_r(n^(-7/50)log^6(2n)). Resta a soma positiva

    T_s=(1/log² n) sum_{p_1<...<p_s<=y,p_1<=n^delta}
                      log p_1 * log(p_1...p_s)/(p_1...p_s).

Ponha u=log p_1/log n, L(u)=1+log(b/u), k=s-1>=1. Por Chebyshev (ou PNT na forma theta(x)<<x) e soma parcial,

    sum_{p_1<q<=y} 1/q << L(u),
    (1/log n)sum_{p_1<q<=y} log q/q << b.

Para cada p_1, a soma sobre k fatores seguintes de suas massas 1/q é no máximo (sum 1/q)^k/k!. A soma ponderada por sum_i log q_i/log n é no máximo (sum log q/(q log n)) (sum 1/q)^(k-1)/(k-1)!: expanda pelo índice distinguido e retire apenas exclusões em soma positiva. A contribuição interna com log d/log n é então

    <<_s u L(u)^k + b L(u)^(k-1)
    <<_s b L(u)^(k-1),

pois u(1+log(b/u))<=b para 0<u<=b. Esta é a economia decisiva: o segundo logaritmo real absorve uma potência de log(1/u), inclusive quando o menor primo é muito pequeno. Não se substitui log d por um valor uniforme antes de somar.

Agrupe p_1 em 2^(-j-1)delta < u <= 2^(-j)delta. A massa (1/log n)sum log p_1/p_1 nessa faixa é O(2^(-j)delta) (ou zero quando o limite superior é <2). L(u)<=1+log(b/delta)+(j+1)log 2. A soma geométrica com peso polinomial dá

    T_s <<_s b delta (1+log(b/delta))^(s-2).

Em s=r-2 a potência é r-4. Com a seção 2 e os restos acima isso demonstra (1), uniformemente em delta variável e sem troca de limites. A constante depende de r e do kernel fixo. O ganho é uma cota real da fronteira de fator pequeno, não uma nova definição do resíduo.

## 5. Fontes, testes, limites

Fontes efetivamente reabertas e conferidas visualmente: S. W. Graham e G. Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2, p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305, eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . Não usamos a eq.(1.4) com aparente erro tipográfico. A forma de Erdős–Turán foi reconferida no texto indexado de J. J. Holt, On a form of the Erdős–Turán inequality, Acta Arithmetica 74 (1996), eq.(1.2), https://bibliotekanauki.pl/articles/1391221.pdf ; a abertura integral falhou. A palestra original de Selberg, The general sieve-method and its place in prime number theory, ICM 1950, pp.286–292, foi localizada em busca; não alegamos leitura integral nesta rodada. O crivo utilizado é derivado explicitamente em 30 e revisado acima. A novidade interna é manter log d na passagem do crivo para a soma dos recíprocos; não reivindicamos prioridade científica.

Código small_factor_pair_boundary_test.js: executado o corpo run em V8 antes da publicação da mesma representação textual. Saída:
{
  "physical": 440,
  "divisorTerms": 149600,
  "nonzero": 439,
  "dominant": 0,
  "bandChecks": 439,
  "exactFloors": 4800,
  "inclusionChecks": 375,
  "momentChecks": 3500,
  "momentTerms": 83700
}

As configurações físicas usam primos distintos enumerados por crivo, raiz quadrada inteira, exp(A) como razão de BigInts, e verificam exatamente o suporte do maior fator, a cota do coeficiente e (2). Os testes de pisos e inclusão-exclusão usam contagem direta independente em janelas pequenas com intervalo de d deliberadamente mais amplo que n^.01; são testes das identidades, não do regime assintótico. Os testes de simétricas elementares usam massas inteiras artificiais e logs substitutos inteiros, verificando em BigInt as duas desigualdades de momentos. Nenhum teste finito certifica o termo de erro analítico, a distribuição de primos ou Lean. Não houve execução separada em Node.

Decisão: explorar a fronteira que os majorantes 91–92 não melhoravam de forma qualitativa, combinando a geometria de dois grandes fatores com a fronteira 51. O resultado não é uniforme em r crescente. Para delta muito pequeno o resto da 51 pode ser melhor; combinar pelo mínimo. Não há melhoria dos quadrados próprios nesta rodada. Não obtivemos a cota assinada global E_Q/H<2 com margem fixa, limiar efetivo, revisão independente ou originalidade estabelecida. A próxima questão útil é investigar se um crivo de três grandes fatores (s=r-3) com banda adaptada permite uma segunda economia de log, sem confundir isso com resolução da paridade. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
